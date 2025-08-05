import argparse

parser = argparse.ArgumentParser()
parser.add_argument("Root", help= "Root of VCF Files")
parser.add_argument("InBED", help= "Input BED File")
parser.add_argument("OutBED", help= "Root of output files")
args = parser.parse_args()

PadLength = 140
Segments = {'PB1':2554,
            'PB2':2560,
            'PA':2431,
            'HA':1984,
            'NP':1777,
            'NA':1690,
            'MP':1262,
            'NS':1118}
Dict = {i:{} for i in Segments}

for Segment in Segments: 
    with open(str(args.Root) + "_" + Segment + "_variants.tsv",'r') as In:
        data = In.readline().rstrip()
        while data:
            data = data.split()
            if data[13] == 'TRUE' and float(data[10]) > 0.5:
                Coord = int(data[1])
                if data[2][0] == "-":        #Deletion
                    DelSize = len(data[2][1:])
                    Dict[Coord] = DelSize
                elif data[2][0] == "+":      #Insertion
                    InsSize = len(data[2][1:])
                    Dict[Coord] = -InsSize
            data = In.readline().rstrip()

Out = open(str(args.OutBED),'w')
with open(str(args.InBED),'r') as In:
    Header = In.readline()
    Out.write(Header)
    data = In.readline().rstrip().split()
    while data:
        StartCoord = int(data[1])
        StopCoord = int(data[2])
        NewStardCoord = StartCoord
        NewStopCoord = StopCoord
        TargetSegment = ''
        for Segment in Segments:
            if Segment in data[0]:
                TargetSegment = Segment
        for i in Dict[TargetSegment]:
            if StartCoord > i:
                NewStardCoord += Dict[TargetSegment][i]
            if StopCoord > i:
                NewStopCoord += Dict[TargetSegment][i]
        if NewStardCoord > PadLength and NewStopCoord < Segments[TargetSegment] - 140:
            NewLine = [data[0]] + [str(NewStardCoord)] + [str(NewStopCoord)] + data[3:]
            Out.write('\t'.join(NewLine) + '\n')
        else:
            pass  ## Rec in pad
        data = In.readline().rstrip().split()
Out.close()