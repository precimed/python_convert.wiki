Making single LD matrix across all chromosomes can be challenging due to memory limitations.
We suggest the following approach:
```
import glob
import os.path
import os
import subprocess
import sys
import pandas as pd

def execute_command(command):
    print("Execute command: {}".format(command))
    print(subprocess.Popen(command.split(), stdout=subprocess.PIPE, stderr=subprocess.STDOUT).communicate()[0].decode("utf-8"))
    #print(subprocess.check_output(command.split()).decode("utf-8"))

ref = {'9m': r'C:\Users\Oleksandr\Documents\GitHub\python_convert\9279485_ref.bim',
       '2m': r'C:\Users\Oleksandr\Documents\GitHub\python_convert\2558411_ref.bim'}
tasks = [('2m', 'p8', 0.8),
         ('2m', 'p2', 0.2),
         ('2m', 'p1', 0.1),
         ('9m', 'p8', 0.8),
         ('9m', 'p2', 0.2),
         ('9m', 'p1', 0.1)]

for template in ref.keys():
    execute_command(r'python C:\Users\Oleksandr\Documents\GitHub\python_convert\genotypes2ref.py --ref {1} --dir .. --keep ../EUR/Panel_subj_list.txt --out ../{0}'.format(template, ref[template]))

for template in ref.keys():
    execute_command('plink --bfile ../{0}/merged --freq --out ../{0}/merged'.format(template))
    execute_command(r'python C:\Users\Oleksandr\Documents\GitHub\python_convert\make_maf_vector.py --ref {1} --bfile ../{0}/merged --savemat mafvec_{0}.mat'.format(template, ref[template]))

for template, thr_name, thr_value in tasks:
    for chr in range(1, 23):  # we skip chr23 - this is intended
        execute_command('plink --bfile ../{0}/merged --chr {3} --r2 gz --ld-window-kb 10000 --ld-window 999999 --ld-window-r2 {2} --out ldmat_{0}_{1}_chr{3}'.format(template, thr_name, thr_value, chr))
        execute_command(r'python C:\Users\Oleksandr\Documents\GitHub\python_convert\make_ld_matrix.py --ref {4} --ldfile ldmat_{0}_{1}_chr{3}.ld.gz --chunksize 1000000 --savemat ldmat_{0}_{1}_chr{3}.mat'.format(template, thr_name, thr_value, chr, ref[template]))
```

Later all matrices can be merged within matlab code.
```
function LDmat = join_ld(file_pattern)
    data.id1 = {}; data.id2 = {};
    for i=1:22
        tmp = load(sprintf('%s_chr%i.mat', file_pattern, i));
        data.id1{i} = tmp.id1'; data.id2{i} = tmp.id2'; nsnp = tmp.nsnp;
    end
    LDmat = sparse(double([data.id1{:}]'), double([data.id2{:}]'), true, double(nsnp), double(nsnp));
    LDmat = LDmat | speye(double(nsnp));
    LDmat = LDmat | (LDmat - LDmat');
end


#folder = 'H:\\ftp\\ip113.ucsd.edu\\1000Genome\\phase3\\build37_released\\tmp';
folder = '/space/syn03/1/data/oleksandr/LDmatrix/tmp';
load(fullfile(folder, 'mafvec_2m.mat'));
filename = 'ldmat_2m_p8'; LDr2_p8sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p8sparse', 'mafvec', '-v7.3'); clear('LDr2_p8sparse');
filename = 'ldmat_2m_p2'; LDr2_p2sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p2sparse', 'mafvec', '-v7.3'); clear('LDr2_p2sparse');
filename = 'ldmat_2m_p1'; LDr2_p1sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p1sparse', 'mafvec', '-v7.3'); clear('LDr2_p1sparse');

load(fullfile(folder, 'mafvec_9m.mat'));
filename = 'ldmat_9m_p8'; LDr2_p8sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p8sparse', 'mafvec', '-v7.3'); clear('LDr2_p8sparse');
filename = 'ldmat_9m_p2'; LDr2_p2sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p2sparse', 'mafvec', '-v7.3'); clear('LDr2_p2sparse');
filename = 'ldmat_9m_p1'; LDr2_p1sparse = join_ld(fullfile(folder, filename)); save(filename, 'LDr2_p1sparse', 'mafvec', '-v7.3'); clear('LDr2_p1sparse');
```