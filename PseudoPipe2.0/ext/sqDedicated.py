#!/usr/bin/env python3

import os
import sys
import threading
import time

# This variation assumes that the nodes are dedicated to this run
# (e.g., via a PBS allocation), so we don't need to check loads on
# the nodes. We just need to track assignments and their completions.

# To allow for node pooling, the user can supply an additional file of
# nodes (which would typically come from another PBS allocation). NOT IMPLEMENTED

class NodePool:
    def __init__(self, checkPBS=True):
        self.nodes = {}  # maps node -> [maxJobsAllowed, jobsAssigned, extraInfo]
        self.freedNodeSem = threading.Semaphore(0)  # allocator will block on this if no node available
        self.monSem = threading.Semaphore()         # used to implement monitor-like access to an instance

        if checkPBS and 'PBS_NODEFILE' in os.environ:
            # Get number of processors per node from environment variable
            ppn = range(int(os.environ.get('SQ_PPN', '1')))
            with open(os.environ['PBS_NODEFILE']) as f:
                for n in f:
                    n = n.strip()
                    for _ in ppn:
                        self.addToPool(n)

    def addToPool(self, n):
        with self.monSem:
            r = self.nodes.get(n, [0, 0, []])
            r[0] += 1
            self.nodes[n] = r

    def drainPool(self):
        # wait for all assigned jobs to finish
        while True:
            with self.monSem:
                # if no jobs are still assigned on any node, return
                if all(r[1] == 0 for r in self.nodes.values()):
                    return
            self.freedNodeSem.acquire()  # wait for something to finish

    def getNode(self):
        # return a node that can be assigned a new job — block if necessary
        while True:
            with self.monSem:
                for n, r in self.nodes.items():
                    if r[1] < r[0]:
                        # this node can take at least one more job
                        r[1] += 1
                        self.nodes[n] = r
                        return n
            self.freedNodeSem.acquire()  # wait for a free node and try again

    def releaseNode(self, n):
        # mark one job on node n as finished
        with self.monSem:
            r = self.nodes[n]
            r[1] -= 1
            self.nodes[n] = r
        self.freedNodeSem.release()  # signal that a node is free

    def removeFromPool(self, n):
        # not used at the moment (intended for use with dynamic node files)
        with self.monSem:
            r = self.nodes.get(n, [0, 0, []])
            r[0] -= 1
            self.nodes[n] = r

def runJob(np, n, j):
    # submit job j to node n using ssh
    cmd = f'ssh -n {n} {j}'
    print(f'launching "{cmd}"')
    os.system(cmd)
    np.releaseNode(n)

def runJobs(jobList):
    # submit each job in jobList to the node pool
    np = NodePool()
    for j in jobList:
        n = np.getNode()  # must call getNode before thread is created
        t = threading.Thread(target=runJob, args=(np, n, j))
        t.start()
    np.drainPool()  # wait for all jobs to complete

if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.stderr.write(f'Usage {sys.argv[0]}: jobFile\n')
        sys.exit(1)

    jobFile = sys.argv[1]
    jobList = []
    with open(jobFile) as f:
        for l in f:
            l = l.strip()
            if l and not l.startswith('#'):
                jobList.append(l)

    runJobs(jobList)

