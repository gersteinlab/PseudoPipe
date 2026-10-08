#!/usr/bin/env python3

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

queue, group = qs.get(q, (q, "gerstein"))
group_opt = f"-W group_list={group}" if group else ""

ppn = '8'
if '.' in numProcs:
    numProcs, ppn = numProcs.split('.')

script = f'''\
#PBS -q {queue} {group_opt} -A Gerstein -N PPipe
#PBS -l nodes={numProcs}:ppn={ppn}

date
export SQ_PPN={ppn}
cd $PBS_O_WORKDIR
{sys.path[0]}/pseudopipe.sh {odir} {rdir} {ddir} {pdir} {edir} 1
date
'''

print(script)

