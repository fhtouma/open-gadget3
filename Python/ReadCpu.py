import pandas as pd
import sys
import os

# Quick and dirty script to parse cpu.txt, does not use any fancy packages

"""
This file converts the cpu timing data given in cpu.txt into a table format.

First argument:     Input file
Second argument:    Output file
Third argument:     Separator to use in output file

If no input file is specified it attempts to read "cpu.txt" from the current directory.
If no output file is specified it writes to "cpu_table.csv" in the current directory.
If no separator is specified a single space is used.
"""

args = list(sys.argv)
if len(args) > 4:
    print("Too many arguments. Aborting.")
    exit()

if len(args) >= 4:
    sep = args[3]
else:
    sep = " "

if len(args) >= 3:
    outfile = os.path.expanduser(args[2])
else:
    outfile = "cpu_table.csv"

if len(args) >= 2:
    infile = os.path.expanduser(args[1])
else:
    infile = "cpu.txt"


entries = []

with open(infile, "r") as f:
    while True:
        header = f.readline().split()
        if not header:
            break

        entries.append({})

        entries[-1]["Step"] = int(header[1][:-1])
        entries[-1]["Time"] = float(header[3][:-1])

        line = f.readline().split()
        while line:
            entries[-1][line[0]] = float(line[1])
            line = f.readline().split()

# Columns specified manually to ensure consistent order
# If any new cpu timings are ever added, add a matching string here
df = pd.DataFrame(
    entries,
    columns=[
        "Step", "Time", "total",
        "treegrav",
            "treebuild", "treeupdate", "treewalk", "treecomm", "treeimbal",
        "pmgrav",
        "sph",
            "density", "denscomm", "densimbal", "hydrofrc", "hydcomm", "hydmisc", "hydnetwork",
            "hydimbal", "hmaxupdate",
        "domain",
        "potential",
        "predict",
        "kicks",
        "i/o",
        "peano",
        "sfrcool",
        "blackholes",
        "fof/subfind",
        "smoothing",
        "conduction",
        "misc"
    ]
)

if df.isnull().values.any():
    print("Warning! Some output values are nan")

columnwidth = 20
print(
    "".rjust(columnwidth),
    "Mean time per step".rjust(columnwidth),
    "Standard Deviation".rjust(columnwidth),
    "Percentage of total".rjust(columnwidth)
)
for column in df.columns:
    if column == "Step" or column == "Time":
        continue
        
    print(
        str(column).rjust(columnwidth),
        str(round(df[column].mean(), 1)).rjust(columnwidth),
        str(round(df[column].std(), 1)).rjust(columnwidth),
        str(round(100 * df[column].sum() / df["total"].sum(), 1)).rjust(columnwidth) + "%"
    )

print("\n\n")
df.to_csv(outfile, index=False, sep=sep)
print(f"Parsed {len(df.index)} cpu steps from {infile} and saved them to {outfile} using separator '{sep}'")
