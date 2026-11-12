#!/usr/bin/env python2

import os, sys, thread, threading, time

#import simpleQueueConfig

# This variation assumes that the nodes are dedicated to this run
# (e.g., via a PBS allocation), so we don't need to check loads on
# the nodes. We just need to track assignments and their completions.

# To allow for node pooling, the user can supply an additional file of
# nodes (which would typically come from another PBS allocation). NOT IMPLEMENTED

class NodePool:
    def __init__(self, checkPBS=True):
        self.nodes = {}
        self.freedNodeSem = threading.Semaphore(0) # allocator will block on this if no node available
        self.monSem = threading.Semaphore()        # used to implement monitor-like access to an instance.

        if checkPBS and 'PBS_NODEFILE' in os.environ:
            ppn = range(int(os.environ['SQ_PPN']))
            [[self.addToPool(n.strip()) for x in ppn] for n in open(os.environ['PBS_NODEFILE'])]

    def addToPool(self, n):
        self.monSem.acquire()
        r = self.nodes.get(n, [0, 0, []]) # per node data: allowed jobs, assigned jobs, extra info (unused)
        r[0] += 1
        self.nodes[n] = r
        self.monSem.release()

    def drainPool(self):
        # wait for all assigned jobs to finish.
        while 1:
            self.monSem.acquire()
            for n, r in self.nodes.iteritems():
                if r[1]:
                    # at least one job still running, wait for something to finish
                    self.monSem.release()
                    break
            else: return  # no jobs assigned --- there is no race wrt
                          # a pending job assignment because this is
                          # called only after all jobs have been assigned
            self.monSem.release()
            self.freedNodeSem.acquire() # wait for any job to finish

    def getNode(self):
        # return a node that can be assigned a new job --- block if
        # necessary for one to become available.
        while 1:
            self.monSem.acquire()
            for n, r in self.nodes.iteritems():
                if r[1] < r[0]:
                    # this node can take at least one more job
                    r[1] += 1
                    self.nodes[n] = r
                    self.monSem.release()
                    return n
            self.monSem.release()
            self.freedNodeSem.acquire() # wait for a free node and try again
        
    def releaseNode(self, n):
        self.monSem.acquire()
        r = self.nodes[n]
        r[1] -= 1
        self.nodes[n] = r
        self.monSem.release()
        self.freedNodeSem.release() # signal a freed node
        
    def removeFromPool(self, n):
        # not used at the moment (intended for use with on the fly changes
        # to a node file).
        self.monSem.acquire()
        r = self.nodes.get(n, [0, 0, []])
        r[0] -= 1
        self.nodes[n] = r
        self.monSem.release()

def runJob(np, n, j):
    cmd = 'ssh -n %s %s'%(n, j)
    print 'launching "%s"' % cmd
    os.system(cmd)
    np.releaseNode(n)
    
def runJobs(jobList):
    np = NodePool()
    for j in jobList:
        # must call getnode in this context *before* thread is created.
        thread.start_new_thread(runJob, (np, np.getNode(), j))
    np.drainPool()

if '__main__' == __name__:
    import sys

    if len(sys.argv) != 2:
        sys.stderr.write('Usage %s: jobFile\n'%sys.argv[0])
        sys.exit(1)
    
    jobList = []
    for l in open(sys.argv[1]):
        l = l.strip()
        if not l or l[0] == '#': continue
        jobList.append(l)

    runJobs(jobList)
