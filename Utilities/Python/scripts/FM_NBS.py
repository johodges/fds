"""
FM_NBS.py

Compute the time for the smoke front to travel between Stations 6 and 2 of the corridor in the FM/NBS Multi-Room Experiments.
The front arrives when the extinction coefficient 5 cm below the ceiling exceeds 0.1 1/m. With this criterion, the photometer
data of Tests 19 and 21 give 19 s and 20 s; the test report gives 21 s for both.
"""

import os
import pandas as pd

outdir = '../../../out/FM_NBS/'
threshold = 0.1

def arrival_time(M, station):
    hit = M[M[f'Sta {station} OD 0.051'] > threshold]
    return hit['Time'].iloc[0] if len(hit) else float('nan')

rows = []
for test in [4, 5, 17, 18, 19, 20, 21, 22]:
    filename = os.path.join(outdir, f'FM_NBS_Test_{test:02d}_devc.csv')
    M = pd.read_csv(filename, skiprows=1)
    M.columns = M.columns.str.strip()
    t6, t2 = arrival_time(M, 6), arrival_time(M, 2)
    rows.append([test, t6, t2, t2 - t6])

df = pd.DataFrame(rows, columns=['Test', 'Arrival Sta 6', 'Arrival Sta 2', 'Transit Time'])
df.to_csv(os.path.join(outdir, 'FM_NBS_Smoke_Transit_Time.csv'), index=False, float_format='%.1f')
