import numpy as np
np.seterr(all="ignore")

import argparse
parser = argparse.ArgumentParser()
parser.add_argument("All1", help="Coverage file")
parser.add_argument("Split1", help="Coverage file with -split")
parser.add_argument("All2", help="Coverage file")
parser.add_argument("Split2", help="Coverage file with -split")
parser.add_argument("--Window", help="Window")
args = parser.parse_args()

All1 = str(args.All1)
Split1 = str(args.Split1)
All2 = str(args.All2)
Split2 = str(args.Split2)
if args.Window:
    Window = int(args.Window)
else:
    Window = 250

def moving_average(arr, window_size):
    window = np.ones(window_size) / window_size
    return np.convolve(arr, window, mode='valid')      

Segments = {'PP755588.1_PB2':2560,
            'PP755587.1_PB1-F2':2567,
            'PP755586.1_PA-X':2431,
            'PP755585.1_NS1':1116,
            'PP755584.1_NP':1777,
            'PP755583.1_NA':1690,
            'PP755582.1_M1':1262,
            'PP755581.1_HA':1984}

AllCov={i:np.array([0]*Segments[i]) for i in Segments}
AllSplit={i:np.array([0]*Segments[i]) for i in Segments}
AllDiff={i:np.array([0]*Segments[i]) for i in Segments}
AllFrac={i:np.array([0]*Segments[i]) for i in Segments}

with open(All1) as In:
    data = In.readline()
    while data:
        data = data.split()
        Segment = data[0].split('_pilon')[0]
        From, To, Coverage = int(data[1]), int(data[2]), int(data[3])
        for i in range(From, To):
            AllCov[Segment][i] += Coverage
        data = In.readline()
        
with open(All2) as In:
    data = In.readline()
    while data:
        data = data.split()
        Segment = data[0].split('_pilon')[0]
        From, To, Coverage = int(data[1]), int(data[2]), int(data[3])
        for i in range(From, To):
            AllCov[Segment][i] += Coverage
        data = In.readline()
    
with open(Split1) as In:
    data = In.readline()
    while data:
        data = data.split()
        Segment = data[0].split('_pilon')[0]
        From, To, Coverage = int(data[1]), int(data[2]), int(data[3])
        for i in range(From, To):
            AllSplit[Segment][i] += Coverage
        data = In.readline()
        
with open(Split2) as In:
    data = In.readline()
    while data:
        data = data.split()
        Segment = data[0].split('_pilon')[0]
        From, To, Coverage = int(data[1]), int(data[2]), int(data[3])
        for i in range(From, To):
            AllSplit[Segment][i] += Coverage
        data = In.readline()

for i in Segments:
    #AllDiff[i] = AllCov[i] - AllSplit[i]
    AllFrac[i] = (AllCov[i] - AllSplit[i])/AllCov[i]
    Max = 'DVG: ' + str((np.nanmax(moving_average(AllFrac[i], Window))*100).round(2)) + '%'
    print(i, Max)