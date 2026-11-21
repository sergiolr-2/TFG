import sys
import os
import numpy as np
import csv

def addStatistics(data):
    return np.concatenate([[np.max(data),np.min(data),np.average(data)], data])

def convertToCsv(in_file):
    out_file = in_file + ".csv"

    with open(in_file, "r") as input:
        lines = input.readlines()

        i = 0
        while (not lines[i].strip() == "Table of times (in seconds):"):
            i += 1

        times = [line.split() for line in lines[i+3:]]

    factor = 24 * 3600

    read = np.array(times[0][1:],dtype=float) / factor
    computation = np.array(times[1][1:],dtype=float) / factor
    communication = np.array(times[2][1:],dtype=float) / factor
    discard = np.array(times[3][1:],dtype=float) / factor
    write = np.array([times[4][1]],dtype=float) / factor
    total = np.array([times[6][4]],dtype=float) / factor

    read = addStatistics(read)
    computation = addStatistics(computation)
    communication = addStatistics(communication)
    discard = addStatistics(discard)
    write = addStatistics(write)


    with open(out_file, "w") as output:
        writer = csv.writer(output, delimiter=";")

        writer.writerow([np.format_float_positional(x) for x in read])
        writer.writerow([np.format_float_positional(x) for x in computation])
        writer.writerow([np.format_float_positional(x) for x in communication])
        writer.writerow([np.format_float_positional(x) for x in discard])
        writer.writerow([np.format_float_positional(x) for x in write])
        writer.writerow([np.format_float_positional(x) for x in total])

# Main
if (len(sys.argv) != 2):
    print("Usage: timestocsv.py [inputfile | inputdir]")
    exit(1)

input = sys.argv[1]

if (os.path.isfile(input)):
    convertToCsv(input)
    print("CSV generated successfully for file "+input)
elif (os.path.isdir(input)):  
    files = os.listdir(input)      
    os.mkdir(f"{input}_csvs")
    for file in files:
        convertToCsv(f"{input}/{file}")
        os.rename(f"{input}/{file}.csv",f"{input}_csvs/{file}.csv")

    print("CSVs generated successfully for directory "+input)
else:
    print("Error: file or directory "+input+" doesn't exist")