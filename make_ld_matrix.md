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

for template, thr_name, thr_value in tasks:
    for chr in range(1, 23):  # we skip chr23 - this is intended
        execute_command('plink --bfile ../{0}/merged --chr {3} --r2 gz --ld-window-kb 10000 --ld-window 999999 --ld-window-r2 {2} --out ldmat_{0}_{1}_chr{3}'.format(template, thr_name, thr_value, chr))
        execute_command(r'python C:\Users\Oleksandr\Documents\GitHub\python_convert\make_ld_matrix.py --ref {4} --ldfile ldmat_{0}_{1}_chr{3}.ld.gz --chunksize 1000000 --savemat ldmat_{0}_{1}_chr{3}.mat'.format(template, thr_name, thr_value, chr, ref[template]))
```

Later all matrices can be merged within matlab code.