#!/usr/bin/env python3
import pandas as pd
import matplotlib.pyplot as plt
import sys

csv = "results/scaling/scaling_results.csv"
df = pd.read_csv(csv)

t1 = df['time_seconds'].iloc[0]
df['speedup'] = t1 / df['time_seconds']

plt.figure(figsize=(8,6))
plt.plot(df['procs'], df['speedup'], marker='o')
plt.plot(df['procs'], df['procs'], '--', label='Ideal Speedup')

plt.xlabel("Número de procesos")
plt.ylabel("Speed-up")
plt.title("Speed-up MPI (Epidemic Simulation)")
plt.legend()
plt.grid(True)
plt.savefig("results/scaling/speedup.png")

print("Saved results/scaling/speedup.png")
