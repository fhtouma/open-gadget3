import pandas as pd
import sys
import os

# Quick and dirty script to parse cpu.txt, does not use any fancy packages

"""
This file converts the cpu timing data given in cpu.txt into a format that can be read by the idl scripts.
Adapted from the old cpu2idl.perl script.

See also ReadCpu.py if you would rather have this data parsed into a dataframe format.

First argument:     Input file
Second argument:    Output file
Third argument:     Compression Level. For a compression level of n, only ever nth block will be read.

If no input file is specified it attempts to read "cpu.txt" from the current directory.
If no output file is specified it writes to "cpu_idl.txt" in the current directory.
If no compression level is specified it uses 50 as a default (this is the value the old perl script used).
"""

args = list(sys.argv)
if len(args) > 4:
    print("Too many arguments. Aborting.")
    exit()

if len(args) >= 4:
    compression = args[3]
else:
    compression = 50

if len(args) >= 3:
    outfile = os.path.expanduser(args[2])
else:
    outfile = "cpu_idl.txt"

if len(args) >= 2:
    infile = os.path.expanduser(args[1])
else:
    infile = "cpu.txt"


count = 0
blocks = 0
f_out = open(outfile, "w")

# Yes, the way this compression thing works is really inelegant. I'm basically copying the perl version here,
# dont judge
with open(infile, "r") as f:
    while True:
        count += 1
        header = f.readline().split()
        if not header:
            break

        if count == compression:
            f_out.write(header[3][:-1])
            f_out.write(" ")

        line = f.readline().split()
        while line:
            if count == compression:
                f_out.write(line[1])
                f_out.write(" ")
            line = f.readline().split()

        if count == compression:
            f_out.write("\n")
            count = 0
            blocks += 1

f.close()

print(f"Parsed {blocks} blocks from {infile} and saved them to {outfile} using compression level '{compression}'")
