#!/usr/bin/env python2

import sys

odir, rdir, ddir, pdir, edir = sys.argv[1:6] 

numProcs = sys.argv[6]

q = 's'
if len(sys.argv) == 8:
    q = sys.argv[7]

qs = {
'amm': ('molinaro', 'molinaro'),
'eph': ('eph', 'eph'),
'fs': ('sigworth', 'sigworth'),
'mg': ('gerstein', 'gerstein'),
'p': ('private', 'private'),
's': ('sandbox', 'sand'),
}
try:
    queue, group = qs[q]
except KeyError:
    #qks = qs.keys()
    #qks.sort()
    #sys.stderr.write('Unrecognized queue (%s): choices are %s\n'%(q, qks))
    #sys.exit(1)
    queue, group = q, "gerstein"

if group: group = '-W group_list=%s'%group

ppn = '8'
if '.' in numProcs:
    numProcs, ppn = numProcs.split('.')

script = '''\
#PBS -q %s %s -A Gerstein -N PPipe
#PBS -l nodes=%s:ppn=%s

date
export SQ_PPN=%s
cd $PBS_O_WORKDIR
%s/pseudopipe.sh %s %s %s %s %s 1
date
'''%(queue, group, numProcs, ppn, ppn, sys.path[0], odir, rdir, ddir, pdir, edir)

print script
