import pickle
import numpy as np
from scipy.sparse import vstack, csr_matrix
import pandas as pd

animals = [
    'Blackbird', 'Cattle', 'Chicken', 'Cat', 'Grackle', 'Skunk', 'Raccoon',
    'PEFA', 'CAGO', 'Goose', 'CATTLE', 'PIGEON', 'Mountain Lion',
    'Canada Goose', 'cattle', 'Domestic Cat', 'GOAT', 'Western Sandpiper',
    'Mallard', 'American Crow', 'Ganada Goose', 'Great Horned Owl',
    'Bald Eagle', 'Red Tailed Hawk', 'Mute Swan', 'Duck', 'Turkey',
    'Snow Goose', 'American Wigeon', 'Turkey Vulture', 'Common Raven',
    'Western Gull', 'Harris Hawk'
]

classification = [
    "Bird (Non-Fowl)", "Mammal", "Bird (Fowl)", "Mammal", "Bird (Non-Fowl)", "Mammal", "Mammal",
    "Other", "Other", "Bird (Fowl)", "Mammal", "Bird (Non-Fowl)", "Mammal",
    "Bird (Fowl)", "Mammal", "Mammal", "Mammal", "Bird (Non-Fowl)",
    "Bird (Fowl)", "Bird (Non-Fowl)", "Bird (Fowl)", "Bird (Non-Fowl)",
    "Bird (Non-Fowl)", "Bird (Non-Fowl)", "Bird (Non-Fowl)", "Bird (Fowl)",
    "Bird (Fowl)", "Bird (Fowl)", "Bird (Fowl)", "Bird (Non-Fowl)",
    "Bird (Non-Fowl)", "Bird (Non-Fowl)", "Bird (Non-Fowl)"
]

key_translation = {
    'Cattle': 'Cattle',
    'Alpaca': 'Livestock',
    'Turkey': 'Poultry',
    'Chicken': 'Poultry',
    'Cat': 'Feline',
    'CATTLE': 'Cattle',
    'CHICKEN': 'Poultry',
    'CAT': 'Feline',
    'Raccoon': 'Other Mammals',
    'Western Kingbird': 'Songbirds',
    'House Sparrow': 'Songbirds',
    'TURKEY': 'Poultry',
    'GOOSE': 'Waterfowl',
    'DOMESTIC CAT': 'Feline',
    'RACCOON': 'Other Mammals',
    'DOMESTIC-CAT': 'Feline',
    'RED FOX': 'Predatory Birds',
    'COMON-GRACKLE': 'Songbirds',
    'HAWK': 'Predatory Birds',
    'Blackbird': 'Songbirds',
    'Grackle': 'Songbirds',
    'Skunk': 'Other Mammals',
    'PEFA': 'Others',
    'CAGO': 'Others',
    'Goose': 'Waterfowl',
    'PIGEON': 'Pigeons',
    'Mountain Lion': 'Other Mammals',
    'Canada Goose': 'Waterfowl',
    'cattle': 'Cattle',
    'Domestic Cat': 'Feline',
    'GOAT': 'Livestock',
    'Western Sandpiper': 'Shorebirds',
    'Mallard': 'Waterfowl',
    'American Crow': 'Songbirds',
    'Ganada Goose': 'Waterfowl',
    'Great Horned Owl': 'Predatory Birds',
    'Bald Eagle': 'Predatory Birds',
    'Red Tailed Hawk': 'Predatory Birds',
    'Mute Swan': 'Waterfowl',
    'Duck': 'Poultry',
    'Snow Goose': 'Waterfowl',
    'American Wigeon': 'Poultry',
    'Turkey Vulture': 'Predatory Birds',
    'Common Raven': 'Songbirds',
    'Western Gull': 'Songbirds',
    'Harris Hawk': 'Predatory Birds',
    'FELINE': 'Feline',
    'Emu': 'Other Birds',
    'EMU': 'Other Birds',
    'Dove': 'Other Birds'
}

custom_colors = {"Bird (Non-Fowl)": "red",
                "Bird (Fowl)": "orange",
                "Mammal": "green",
                "Other": "black"}

Groupings = dict(zip(animals, classification)) 

PadLength = 0
Segments =  {'PB1': 2274,
             'PB2': 2280,
             'PA': 2151,
             'HA': 1704,
             'NP': 1497,
             'NA': 1410,
             'MP': 982,
             'NS': 838}

Codons = {'ACC': 'T', 'GTC': 'V', 'ACA': 'T', 'ACG': 'T',
          'GTT': 'V', 'AAC': 'N', 'CCT': 'P', 'TGG': 'W',
          'AGC': 'S', 'ATC': 'I', 'CAT': 'H', 'AAT': 'N',
          'AGT': 'S', 'ACT': 'T', 'GTG': 'V', 'CAC': 'H',
          'AAA': 'K', 'CCG': 'P', 'CCA': 'P', 'CAA': 'Q',
          'CCC': 'P', 'GGT': 'G', 'TCT': 'S', 'GCG': 'A',
          'TGC': 'C', 'CAG': 'Q', 'TGA': 'STOP', 'TAT': 'Y',
          'CGG': 'R', 'TCG': 'S', 'AGG': 'R', 'GGG': 'G',
          'TCC': 'S', 'TCA': 'S', 'GAA': 'E', 'TAA': 'STOP',
          'GGA': 'G', 'TAC': 'Y', 'CGT': 'R', 'TAG': 'STOP',
          'ATA': 'I', 'GCA': 'A', 'CTT': 'L', 'GGC': 'G',
          'ATG': 'M', 'CTG': 'L', 'GAG': 'E', 'CTC': 'L',
          'AGA': 'R', 'CTA': 'L', 'GCC': 'A', 'AAG': 'K',
          'GAT': 'D', 'TTT': 'F', 'GAC': 'D', 'GTA': 'V',
          'CGA': 'R', 'GCT': 'A', 'TGT': 'C', 'ATT': 'I',
          'TTG': 'L', 'TTA': 'L', 'CGC': 'R', 'TTC': 'F'}
Bases = ['A', 'C', 'G', 'T']
AAIndex = ['A','C','D','E','F',
           'G','H','I','K','L',
           'M','N','P','Q','R',
           'S','T','V','W','Y']

def Rev_Comp(Seq):
        Seq = Seq.upper()
        basecomplement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
        letters = list(Seq)
        letters = [basecomplement[base] for base in letters]
        return ''.join(letters)[::-1]
    
def AA(Nt, Mut, Segment):
    GeneLength = Segments[Segment]
    if Nt > PadLength and Nt < GeneLength - PadLength:
        AdNt = Nt - PadLength
        CodonStart = AdNt - (AdNt-1)%3
        Coord = int(CodonStart/3 + 1)
        Register = (AdNt-1)%3 ##-1 for python 0-based coord
        WtCodon = Refs[Segment][PadLength + CodonStart - 1:PadLength + 2 + CodonStart]
        WtAA = Codons[WtCodon]
        MutCodon = list(WtCodon)
        MutCodon[Register] = Mut
        MutCodon = ''.join(MutCodon)
        MutAA = Codons[MutCodon]
        #print(Nt, AdNt, CodonStart, Coord, Register, WtCodon, WtAA, MutCodon, MutAA)
        if MutAA != WtAA:
            return WtAA+str(Coord)+MutAA
        else:
            pass#return 'Synonymous'

Refs = {}
File = 'BaseRef.fasta'
with open(File, 'r') as FASTAIN:
    line = FASTAIN.readline().rstrip()
    seq = ''
    ref = line.split()[0]
    while line:
        if ">" in line:
            Refs[ref] = seq
            seq = ''
            ref = line.split()[0][1:]
        else:
            seq += line
        line = FASTAIN.readline().rstrip()
    Refs[ref] = seq    

class MetaData(object):
    def __init__(self, Header, line):
        # Ensure the number of attributes matches the number of values
        if len(Header) != len(line):
            raise ValueError("Number of attributes and values must match.")
        for attribute, value in zip(Header, line):
            setattr(self, attribute, value)
        try:
            self.Group = Groupings[self.Host]
        except: 
            self.Group = 'Other'
        self.DVGs = {i:0 for i in Segments}
        self.SNVs = {i:[] for i in Segments}
        self.AASNVs = {i:[] for i in Segments}
        self.MVs = {i:{} for i in Segments}
        self.AAMVs = {i:{} for i in Segments}
        self.Events = {i:{} for i in Segments} 
        self.MicroEvents = {i:{} for i in Segments} 
        self.SegmentGenotypes = {i:{} for i in Segments} 
        self.ReadCounts = {i:0 for i in Segments} 
        self.ReadCountsR1 = {i:0 for i in Segments} 
        self.ReadCountsR2 = {i:0 for i in Segments} 
    def __str__(self):
        return self.Name

Files = []
Samples = {}   
Absent = 0     
PassFiles = set()
FailFiles = set()
with open('SraRunTable_automated_30Jul25.tsv', 'r') as In:
    MetaHeader = In.readline().rstrip().split('\t')
    Data = In.readline()
    while Data:
        data = Data.split('\t')
        try:
            open('DVG_Reports_30Jul25/' + data[0] + '_DVG.report.txt','r')
            Files.append(data[0])
            Samples[data[0]] = MetaData(MetaHeader, data)
        except:
            Absent += 1
            FailFiles.add(data[0])
            print('Absent: ' + data[0])
        Data = In.readline()        
print(str(Absent) + " files are Absent")


Hosts = {}
Sources = {}
Types = {}
for i in Samples:
    if Samples[i].Host in Hosts:
        Hosts[Samples[i].Host] += 1
    else:
        Hosts[Samples[i].Host] = 1          
    if Samples[i].isolation_source in Sources:
        Sources[Samples[i].isolation_source] += 1
    else:
        Sources[Samples[i].isolation_source] = 1
    Samples[i].SampleSummary = Samples[i].Host.lower() + "_" + Samples[i].isolation_source.lower()
    if Samples[i].SampleSummary in Types:
        Types[Samples[i].SampleSummary] += 1
    else:
        Types[Samples[i].SampleSummary] = 1   

N = len(Files)
DVGs = {i:[0.0]*N for i in Segments}
SNVs = {i:{} for i in Segments}
MVs = {i:{} for i in Segments}
Events = {i:{} for i in Segments}
MicroEvents = {i:{} for i in Segments}
AllVirusGenotypes = {}  
AllSegmentGenotypes = {i:{} for i in Segments}  

n=0
print("Compiling DVG reports, Recombinations and Mapping States from Files")

for File in Files:
    try:
        with open('DVG_Reports_30Jul25/' + File + '_DVG.report.txt','r') as In:
            Data = In.readline()
            while Data:
                Segment, x, Freq = Data.split()
                DVGs[Segment][n] = float(Freq[:-1])
                Samples[File].DVGs[Segment] = float(Freq[:-1]) 
                Data = In.readline()    
    
        with open('IntraBED_30Jul25/' + File + '_ViReMa_comb_Recombination_Results.bed','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                Event = Data[1] + "_" + Data[2]# + "_" + Data[5]
                Count = int(Data[4])
                Gap = max(int(Data[1]), int(Data[2])) - min(int(Data[1]), int(Data[2])) - 1
                #if Data[5] == '+':
                if Gap > 24:
                    if Event not in Events[Segment]:
                        Events[Segment][Event] = [0]*N
                        Events[Segment][Event][n] = Count
                    else:
                        Events[Segment][Event][n] = Count
                    Samples[File].Events[Segment][Event] = Count
                    #FileList.append(File)
                else:
                    if Event not in MicroEvents[Segment]:
                        MicroEvents[Segment][Event] = [0]*N
                        MicroEvents[Segment][Event][n] = Count
                    else:
                        MicroEvents[Segment][Event][n] = Count
                    Samples[File].MicroEvents[Segment][Event] = Count
                Data = In.readline()
        with open('Final_Mapping_Stats/' + File + '_1.fastq.coverage-stats.txt','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                Numreads = int(Data[3])
                Samples[File].ReadCountsR1[Segment] = Numreads
                Data = In.readline()
        with open('Final_Mapping_Stats/' + File + '_2.fastq.coverage-stats.txt','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                Numreads = int(Data[3])
                Samples[File].ReadCountsR2[Segment] = Numreads
                Data = In.readline()
        for Segment in Segments:
            Samples[File].ReadCounts[Segment] = Samples[File].ReadCountsR1[Segment] + Samples[File].ReadCountsR2[Segment]
        n+=1
    except:
        FailFiles.add(File)
        print("Error with file: " + File)
    #print(n)
    
# ##Read in genotype from genoflu tsv file
# with open('genoflu_results.tsv','r') as In:
#     Header = In.readline().split('\t')
#     Data = In.readline().split('\t')
#     Sample = Data[0]
#     Samples[Sample].VirusGenotype = Data[3]
#     if Data[3] not in AllVirusGenotypes:
#         AllVirusGenotypes[Data[3]] = 1
#     else:
#         AllVirusGenotypes[Data[3]] += 1
#     SegmentGenotypes = Data[4].split()
#     for i in SegmentGenotypes:
#         Segment, SegmentGenotype = i.split(':')
#         SegmentGenotype = SegmentGenotype.split(',')[0]
#         for j in AllSegmentGenotypes:
#             if Segment in j:
#                 if SegmentGenotype not in AllSegmentGenotypes[j]:
#                     AllSegmentGenotypes[j][SegmentGenotype] = 1
#                 else:
#                     AllSegmentGenotypes[j][SegmentGenotype] += 1
#         for j in Samples[File].SegmentGenotypes:
#             if Segment in j:
#                 Samples[File].SegmentGenotypes[j] = SegmentGenotype
#     In.close()
    
##Read in genotype from genoflu tsv file
print("Compiling genotypes from File")
with open('genoflu_results.tsv','r') as In:
    Header = In.readline().split('\t')
    Data = In.readline()
    while Data:
        Data = Data.split('\t')
        if Data[0] not in Samples:
            print(Data[0])
            FailFiles.add(Data[0])
        else:
            Samples[Data[0]].VirusGenotype = Data[3]
            if Data[3] not in AllVirusGenotypes:
                AllVirusGenotypes[Data[3]] = 1
            else:
                AllVirusGenotypes[Data[3]] += 1
            Samples[Data[0]].SegmentGenotypes = Data[4]
        Data = In.readline()
    
for Sample in Samples:
    if not hasattr(Samples[Sample], 'VirusGenotype'):
        FailFiles.add(Sample)

for Sample in Samples:
    if Sample not in FailFiles:
        PassFiles.add(Sample)
print("Pass N: " + str(len(PassFiles)))
print("Fail N: " + str(len(FailFiles)))
    
#############################################    MAKING OUTPUT FILE
MetaHeader = MetaHeader[:-1] #### REMOVE Final Empty 'Strain' Column
SaveAttrStr = ['Group',
               'SampleSummary',
               'VirusGenotype',
               'SegmentGenotypes']
SaveAttrDict = ['SNVs',
                'AASNVs',
                'MVs',
                'AAMVs',
                'ReadCounts',
                'DVGs']
SaveAttrDictHeader = []
for i in SaveAttrDict:
    [SaveAttrDictHeader.append(i + ":" + j) for j in Segments]
FinalHeader = MetaHeader + SaveAttrStr + SaveAttrDictHeader  
 
print("Writing out TestReport")
Out = open('FluDVG_Dataset_Report_30Jul25.tsv', 'w')
Out.write('\t'.join(FinalHeader) + '\n')
for File in PassFiles:
    for i in MetaHeader:
        Out.write(getattr(Samples[File], i) + '\t')
    for i in SaveAttrStr:
        Out.write(getattr(Samples[File], i) + '\t')
    for i in SaveAttrDict:
        TempDict = getattr(Samples[File], i)
        for Segment in Segments:
            Out.write(str(TempDict[Segment]) + '\t')
    Out.write('\n')
Out.close()

# CSR_Events = {}
# for Segment in Events:
#     CurrEvents = list(Events[Segment].keys())
#     sparse_rows = [csr_matrix(Events[Segment][i]) for i in CurrEvents]
#     CSR_Events[Segment] = vstack(sparse_rows)  # CSR format
#FileList = Samples.keys()
EventsDF = {}
for Segment in Events:
    Event_ids = list(Events[Segment].keys())
    sparse_rows = [csr_matrix(Events[Segment][Event]) for Event in Event_ids]
    matrix = vstack(sparse_rows)  # shape: (n_samples, n_features)
    df = pd.DataFrame.sparse.from_spmatrix(matrix, index=Event_ids, columns=File)
    EventsDF[Segment] = df

AllData = [Samples,
           Files,
           N, 
           DVGs,
           SNVs,
           MVs,
           EventsDF,
           MicroEvents,
           AllVirusGenotypes,  
           AllSegmentGenotypes,
           Groupings,
           Hosts,
           Sources,
           Types]

print("Pickling all Data")
with open('FluDVG_FinalSamplesDict_30Jul25.pkl', 'wb') as Out:
    pickle.dump(AllData, Out)
    
MostData = [Samples,
           Files,
           N, 
           DVGs,
           #SNVs,
           #MVs,
           #Events,
           MicroEvents,
           AllVirusGenotypes,  
           AllSegmentGenotypes,
           Groupings,
           Hosts,
           Sources,
           Types]

print("Pickling Some Data")
with open('FluDVG_FinalSamplesDict_mRec_30Jul25.pkl', 'wb') as Out:
    pickle.dump(MostData, Out)