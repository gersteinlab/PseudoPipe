#!/usr/bin/env python3
"""
SLURM Job Array Utilities

Provides functions for submitting and monitoring SLURM job arrays.
Used by parallelized pipeline stages (e.g., TFASTY alignment).
"""

import os
import re
import subprocess
import time
import logging
from pathlib import Path
from typing import List, Optional


def submit_job_array(
    script_path: str,
    array_size: int,
    job_name: str,
    output_dir: str,
    time: str = '02:00:00',
    mem_per_cpu: str = '5G',
    partition: str = os.environ.get('PPR_ARRAY_PARTITION', 'pi_gerstein'),
    args: Optional[List[str]] = None,
    max_concurrent: int = 50,
    logger: Optional[logging.Logger] = None
) -> Optional[str]:
    """
    Submit a SLURM job array.
    
    Args:
        script_path: Path to the shell script to run
        array_size: Number of tasks in the array (1 to array_size)
        job_name: Name for the SLURM job
        output_dir: Directory for SLURM output logs
        time: Wall time limit (default: 2 hours)
        mem_per_cpu: Memory per CPU (default: 5G). Tunable to optimize queue time.
        partition: SLURM partition (default: pi_gerstein)
        args: Additional arguments to pass to the script
        max_concurrent: Maximum concurrent array tasks (throttle)
        logger: Optional logger for output
        
    Returns:
        Job ID string if successful, None if failed
    """
    log = logger or logging.getLogger(__name__)
    
    # Ensure output directory exists
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    
    # Build sbatch command
    # Use %throttle to limit concurrent tasks (e.g., --array=1-100%20)
    array_spec = f"1-{array_size}"
    if max_concurrent and max_concurrent < array_size:
        array_spec = f"1-{array_size}%{max_concurrent}"
    
    sbatch_cmd = [
        'sbatch',
        f'--job-name={job_name}',
        f'--array={array_spec}',
        f'--time={time}',
        f'--mem-per-cpu={mem_per_cpu}',
        f'--partition={partition}',
        *(['--requeue'] if os.environ.get('PPR_SLURM_REQUEUE', '1') == '1' else []),  # auto-rerun array tasks preempted on scavenge (avoids silent chunk loss); PPR_SLURM_REQUEUE=0 disables
        f'--output={output_dir}/slurm_{job_name}_%A_%a.out',
        f'--error={output_dir}/slurm_{job_name}_%A_%a.err',
        script_path
    ]
    
    # Add script arguments
    if args:
        sbatch_cmd.extend(args)
    
    log.info(f"Submitting job array: {job_name} ({array_size} tasks, max {max_concurrent} concurrent)")
    log.debug(f"Command: {' '.join(sbatch_cmd)}")
    
    try:
        result = subprocess.run(
            sbatch_cmd,
            capture_output=True,
            text=True,
            timeout=60
        )
        
        if result.returncode != 0:
            log.error(f"sbatch failed: {result.stderr}")
            return None
        
        # Parse job ID from output: "Submitted batch job 12345678"
        match = re.search(r'Submitted batch job (\d+)', result.stdout)
        if match:
            job_id = match.group(1)
            log.info(f"Submitted job array {job_id}")
            return job_id
        else:
            log.error(f"Could not parse job ID from: {result.stdout}")
            return None
            
    except subprocess.TimeoutExpired:
        log.error("sbatch command timed out")
        return None
    except Exception as e:
        log.error(f"Error submitting job: {e}")
        return None


def wait_for_completion(
    job_id: str,
    num_tasks: int,
    output_dir: str,
    poll_interval: int = 30,
    timeout: int = 86400,
    logger: Optional[logging.Logger] = None
) -> bool:
    """
    Wait for a SLURM job array to complete.
    
    Uses sacct to check job status. Returns when all tasks are COMPLETED
    or if any task FAILED/TIMEOUT/CANCELLED.
    
    Args:
        job_id: SLURM job ID (array master)
        num_tasks: Expected number of tasks
        output_dir: Directory where completion markers are written
        poll_interval: Seconds between status checks (default: 30)
        timeout: Maximum wait time in seconds (default: 24 hours)
        logger: Optional logger
        
    Returns:
        True if all tasks completed successfully, False otherwise
    """
    log = logger or logging.getLogger(__name__)
    start_time = time.time()
    
    log.info(f"Waiting for job {job_id} ({num_tasks} tasks)...")
    
    while True:
        elapsed = time.time() - start_time
        if elapsed > timeout:
            log.error(f"Timeout waiting for job {job_id} after {timeout}s")
            return False
        
        # Check job status via sacct
        status = get_job_status(job_id, log)
        
        if status is None:
            # Job not yet visible in sacct, wait and retry
            time.sleep(poll_interval)
            continue
        
        completed = status.get('COMPLETED', 0)
        failed = (status.get('FAILED', 0) + status.get('TIMEOUT', 0)
                  + status.get('NODE_FAIL', 0) + status.get('OUT_OF_MEMORY', 0)
                  + status.get('BOOT_FAIL', 0))
        # CANCELLED/PREEMPTED are NOT failures when the array is submitted with --requeue:
        # the scheduler reruns the task, so treat them as still in-flight.
        cancelled = status.get('CANCELLED', 0) + status.get('PREEMPTED', 0)
        running = status.get('RUNNING', 0)
        pending = status.get('PENDING', 0) + status.get('REQUEUED', 0)

        log.info(f"Job {job_id}: {completed}/{num_tasks} done, "
                 f"{running} running, {pending} pending, {cancelled} preempted/requeuing, "
                 f"{failed} failed [{int(elapsed)}s elapsed]")

        # Genuine, non-recoverable failures -> abort.
        if failed > 0:
            log.error(f"Job {job_id} had {failed} genuinely failed task(s) (FAILED/TIMEOUT/NODE_FAIL/OOM)")
            return False

        # All tasks finished successfully.
        if completed >= num_tasks:
            log.info(f"Job {job_id} completed successfully ({completed} tasks)")
            return True

        # Stall guard: nothing running or pending but not all done -> preempted tasks are
        # NOT requeuing (e.g. job cancelled outright). Don't hang for the full timeout.
        if running == 0 and pending == 0 and completed < num_tasks:
            log.error(f"Job {job_id} stalled: {completed}/{num_tasks} completed, "
                      f"{cancelled} cancelled/preempted with none requeuing")
            return False

        time.sleep(poll_interval)


def get_job_status(job_id: str, logger: logging.Logger) -> Optional[dict]:
    """
    Get status counts for a job array via sacct.
    
    Args:
        job_id: SLURM job ID
        logger: Logger instance
        
    Returns:
        Dict of {state: count} or None if job not found
    """
    try:
        # Query sacct for all array tasks (JobID + State so we can dedupe per task)
        result = subprocess.run(
            ['sacct', '-j', job_id, '--format=JobID,State', '--noheader', '--parsable2'],
            capture_output=True,
            text=True,
            timeout=30
        )

        if result.returncode != 0:
            return None

        # A task that is preempted and requeued (--requeue, e.g. on scavenge) appears as
        # MULTIPLE sacct rows for the SAME array-task JobID (e.g. CANCELLED then later
        # RUNNING/COMPLETED). Collapse to ONE state per task id, taking the most-advanced
        # state, so a requeued task is not double-counted as both cancelled and completed.
        PRIORITY = {
            'COMPLETED': 5, 'RUNNING': 4, 'PENDING': 3, 'REQUEUED': 3, 'RESIZING': 3,
            'SUSPENDED': 3, 'CANCELLED': 2, 'PREEMPTED': 2,
            'FAILED': 1, 'TIMEOUT': 1, 'NODE_FAIL': 1, 'OUT_OF_MEMORY': 1, 'BOOT_FAIL': 1,
        }
        best = {}  # task JobID -> (priority, state)
        for line in result.stdout.strip().split('\n'):
            if not line:
                continue
            parts = line.split('|')
            if len(parts) < 2:
                continue
            jid, state = parts[0], parts[1]
            if '.batch' in jid or '.extern' in jid:
                continue
            state = state.split()[0].split('+')[0]  # "CANCELLED by 12345" -> "CANCELLED"
            prio = PRIORITY.get(state, 0)
            if jid not in best or prio > best[jid][0]:
                best[jid] = (prio, state)

        states = {}
        for _, st in best.values():
            states[st] = states.get(st, 0) + 1

        return states if states else None
        
    except Exception as e:
        logger.debug(f"Error checking job status: {e}")
        return None


def cancel_job(job_id: str, logger: Optional[logging.Logger] = None) -> bool:
    """
    Cancel a SLURM job.
    
    Args:
        job_id: Job ID to cancel
        logger: Optional logger
        
    Returns:
        True if cancelled successfully
    """
    log = logger or logging.getLogger(__name__)
    
    try:
        result = subprocess.run(
            ['scancel', job_id],
            capture_output=True,
            text=True,
            timeout=30
        )
        
        if result.returncode == 0:
            log.info(f"Cancelled job {job_id}")
            return True
        else:
            log.error(f"Failed to cancel job {job_id}: {result.stderr}")
            return False
            
    except Exception as e:
        log.error(f"Error cancelling job: {e}")
        return False


def check_slurm_available() -> bool:
    """Check if SLURM commands are available."""
    try:
        result = subprocess.run(
            ['squeue', '--version'],
            capture_output=True,
            text=True,
            timeout=10
        )
        return result.returncode == 0
    except Exception:
        return False


if __name__ == '__main__':
    # Quick test
    if check_slurm_available():
        print("SLURM is available")
    else:
        print("SLURM not available (running locally?)")

