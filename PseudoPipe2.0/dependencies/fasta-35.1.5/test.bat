rem ""
rem "starting fasta35_t - protein on win32"
rem ""
fasta35_t -q -m 6 -Z 100000 mgstm1.aa:1-100 q > test_m1.ok2_t.html
fasta35_t -S -q -z 11 -O test_m1.ok2_t_p25 -s P250 mgstm1.aa:100-218 q
rem "done"
rem "starting fastxy35_t"
fastx35_t -m 9c -S -q mgtt2_x.seq q 1 > test_t2.xk1_t
fasty35_t -S -q mgtt2_x.seq q > test_t2.yk2_t
fastx35_t -m 9c -S -q -z 2 mgstm1.esq a > test_m1.xk2_tz2
fasty35_t -S -q -z 2 mgstm1.esq a > test_m1.yk2_tz2
rem "done"
rem "starting fastxy35_t rev"
fastx35_t -m 9c -q -m 5 mgstm1.rev q > test_m1.xk2r_t
fasty35_t -q -m 5 -M 200-300 -z 2 mgstm1.rev q > test_m1.yk2r_tz2
fasty35_t -q -m 5 -z 11 mgstm1.rev q > test_m1.yk2rz11_t
rem "done"
rem "starting ssearch35_t"
ssearch35_t -m 9c -S -z 3 -q mgstm1.aa  q > test_m1.ss_tz3
ssearch35_t -q -M 200-300 -z 2 -Z 100000 -s P250 mgstm1.aa q > test_m1.ss_t_p25
rem "starting ssearch35_t"
ssearch35sse2_t -m 9c -S -z 3 -q mgstm1.aa  q > test_m1.ss_tz3sse2
ssearch35sse2_t -q -M 200-300 -z 2 -Z 100000 -s P250 mgstm1.aa q > test_m1.ss_t_p25sse2
rem "done"
rem "starting prss/prfx35"
ssearch35_t -q -k 1000 -A mgstm1.aa xurt8c.aa  > test_m1.rss
fastx35_t -q -k 1000 -A mgstm1.esq xurt8c.aa > test_m1.rfx
rem "done"
rem "starting fasta35_t - DNA"
fasta35_t -S -q -z 2 mgstm1.seq %M 4 > test_m1.ok4_tz2
fasta35_t -S -q mgstm1.rev %M 4 > test_m1.ok4r_t
rem "done"
rem "starting tfastxy35_t"
tfastx35_t -m 9c -q -i -3 -m 6 mgstm1.aa %p > test_m1.tx2_t.html
tfasty35_t -q -i -3 -N 5000 mgstm1.aa %p > test_m1.ty2_t
rem "done"
rem "starting fastf35_t"
fastf35_t -q m1r.aa q > test_mf.ff_t
fastf35 -q m1r.aa q > test_mf.ff_s
rem "done"
rem "starting tfastf35_t"
tfastf35_t -q m1r.aa %m > test_mf.tf_tr
rem "done"
rem "starting fasts35_t"
fasts35_t -q -V '*?@' ngts.aa q > test_m1.fs1_t
fasts35_t -q ngt.aa q > test_m1.fs_t
fasts35_t -q -n mgstm1.nts m > test_m1.nfs_t
rem "done"
rem "starting tfasts35_t"
tfasts35_t -q n0.aa %m > test_m1.ts_r
rem "done"
rem "starting fasta35 - protein"
fasta35 -q -z 2 mgstm1.aa q 1 > test_m1.ok1z2
fasta35 -q -s P250 mgstm1.aa q > test_m1.ok2_p25 
rem "done"
rem "starting fastx3"
fastx35 -m 9c -q mgstm1.esq q > test_m1.ok2x 
rem "done"
rem "starting fasty3"
fasty35 -q mgstm1.esq q > test_m1.ok2y 
rem "done"
rem "starting fasta35 - DNA "
fasta35 -m 9c -q mgstm1.seq M 4 > test_m1.ok4 
rem "done"
rem "starting ssearch3"
ssearch35 -S -q -z 2 mgstm1.aa q > test_m1.ss_z2
ssearch35 -q -s P250 mgstm1.aa q > test_m1.ss_p25 
ssearch35sse2 -S -q -z 2 mgstm1.aa q > test_m1.ss_z2_sse2
ssearch35sse2 -q -s P250 mgstm1.aa q > test_m1.ss_p25_sse2 
rem "done"
rem "starting tfastxy3"
tfastx35 -q mgstm1.aa M > test_m1.tx2 
tfasty35 -m 9c -q mgstm1.aa M > test_m1.ty2 
rem "done"
rem "starting fasts35"
fasts35 -q -V '@?*' ngts.aa q > test_m1.fs1
fasts35 -q ngt.aa q > test_m1.fs
rem "done"
