import pickle
from scipy.sparse import vstack, csr_matrix
import pandas as pd
import math
import re
InDel_regex = re.compile(r"[+-]?[^\W\d_]+|\d+")

##Variables (Edit here or add Argparse in future reanayses)
##Variables here valid for Aug2025
VarLim = 0.03
VarThreshold = 0.75
PadLength = 0
Bases = ['A', 'C', 'G', 'T']
Segments =  {'PB1': 2274,
             'PB2': 2280,
             'PA': 2151,
             'HA': 1704,
             'NP': 1497,
             'NA': 1410,
             'MP': 982,
             'NS': 838}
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
        self.DVGs = {i:0 for i in Segments}
        self.SNVs = {i:[] for i in Segments}
        self.InDels = {i:[] for i in Segments}
        self.AASNVs = {i:[] for i in Segments}
        self.MVs = {i:{} for i in Segments}
        #self.AAMVs = {i:{} for i in Segments}
        self.Events = {i:{} for i in Segments}
        self.EventsNTs = {i:{} for i in Segments}
        self.CopyBacks = {i:{} for i in Segments}
        self.CopyBacksNTs = {i:{} for i in Segments}
        self.Fusions = {i:{} for i in Segments}
        self.FusionsNTs = {i:{} for i in Segments}
        self.Insertions = {i:{} for i in Segments}
        self.InsertionsNTs = {i:{} for i in Segments}
        self.MicroEvents = {i:{} for i in Segments}
        self.MicroEventsNTs = {i:{} for i in Segments}
        self.SegmentGenotypes = {i:{} for i in Segments}
        self.ReadCounts = {i:0 for i in Segments}
        self.ReadCountsR1 = {i:0 for i in Segments}
        self.ReadCountsR2 = {i:0 for i in Segments}
        self.SegmentLengths = {i:0 for i in Segments}
        self.SegmentJFreq = {i:{} for i in Segments} 
        self.SegmentUFreq = {i:{} for i in Segments} 
        self.SegmentFFreq = {i:{} for i in Segments} 
        self.SegmentCPFreq = {i:{} for i in Segments} 
        self.SegmentEntropy = {i:{} for i in Segments} 
    def __str__(self):
        return self.Name

Files = []
Samples = {}   
Absent = 0     
PassFiles = set()
FailFiles = set()
with open('SraRunTable_automated_22Sept25.tsv', 'r') as In:
    MetaHeader = In.readline().rstrip().split('\t')
    Data = In.readline()
    while Data:
        data = Data.split('\t')
        try:
            open('DVG_Reports_22Sept25/' + data[0] + '_DVG.report.txt','r')
            Files.append(data[0])
            Samples[data[0]] = MetaData(MetaHeader, data)
        except:
            Absent += 1
            FailFiles.add(data[0])
            print('Absent: ' + data[0])
        Data = In.readline()        
print(str(Absent) + " files are Absent")

def ShannonEntropy(EventValues):
    Total = sum(EventValues)
    H = 0
    if Total > 0:
        for i in EventValues:
            P = i/Total
            if P != 0:
                Hi = P *(math.log(P,2))
                H-=Hi
            else:
                pass
    else:
            pass
    return H

def FindFuzz(DonorSeq, AcceptorSeq):
        ##Var from ViReMa_Compilation Module
        ##Relies on accuracy of Seq reporting in BED12 file from ViReMa
        ##Validated 22Sept25
        uHomology = ''
        LeftHomology = ''
        RightHomology = ''
        UpstreamDonorSeq, DownstreamDonorSeq = DonorSeq.split("|")
        UpstreamAcceptorSeq, DownstreamAcceptorSeq = AcceptorSeq.split("|")
        for i in range(len(UpstreamAcceptorSeq)):
                try:
                    if UpstreamAcceptorSeq[-i-1] == UpstreamDonorSeq[-i-1]:
                            LeftHomology += UpstreamAcceptorSeq[-i-1]
                    else:
                            break
                except:
                        break
        LeftHomology = LeftHomology[::-1]
        for i in range(len(DownstreamDonorSeq)):
                try:
                    if DownstreamAcceptorSeq[i] == DownstreamDonorSeq[i]:
                            RightHomology += DownstreamAcceptorSeq[i]
                    else:
                            break
                except:
                        break
        uHomology = LeftHomology + RightHomology
        return uHomology

N = len(Files)
DVGs = {i:[0.0]*N for i in Segments}
SNVs = {i:{} for i in Segments}
MVs = {i:{} for i in Segments}
Events = {i:{} for i in Segments}
MicroEvents = {i:{} for i in Segments}
AllVirusGenotypes = {}  
AllSegmentGenotypes = {i:{} for i in Segments}  

n=0
Nofix, Fix = 0,0
print("Compiling DVG reports, Recombinations and Mapping States from Files")
for File in Files:
    try:
        with open('Final_Mapping_Stats/' + File + '_1.fastq.coverage-stats.txt','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                SegmentLength = int(Data[2])
                Samples[File].SegmentLengths[Segment] = SegmentLength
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
            with open('variants/' + File + "_" + Segment + "_variants.tsv", 'r') as In:
                Header = In.readline()
                Data = In.readline().rstrip()
                while Data:
                    Data = Data.split()
                    Ref = Data[0]
                    Coord = Data[1]
                    RefNT = Data[2]
                    AltNT = Data[3]
                    #Metrics = Data[7].split(';')
                    Filter = Data[6]
                    #AF = float(Metrics[-1].split("=")[-1])
                    ALTDP = float(Data[7])
                    ALTFREQ = float(Data[10])
                    ALLDP = float(Data[11])
                    PASS = Data[13]
                    AAFeature = Data[14].split(":")[0]
                    Ref_AA = Data[16]
                    ALT_AAData = Data[18]
                    AA_Coord = Data[19]
                    MV = ALTDP/ALLDP
                    if ALLDP > 100:# and Filter in ['PASS', 'Amb']:
                        if MV > VarLim and MV < (1.0-VarLim):
                            #print(Ref, RefNT, Coord, AltNT, MV)
                            Annotation = RefNT + Coord + AltNT
                            Samples[File].MVs[Segment][Annotation] = MV
                    if PASS == 'TRUE' and ALTFREQ > VarThreshold:
                        if "+" in AltNT or "-" in AltNT:
                            ##INDEL
                            InDel = RefNT + Coord + AltNT
                            Samples[File].InDels[Segment].append(InDel)
                        else:
                            SNV = RefNT + Coord + AltNT 
                            Samples[File].SNVs[Segment].append(SNV)
                            if Ref_AA != ALT_AAData:
                                AASNV = AAFeature + ":" + Ref_AA + AA_Coord + ALT_AAData
                                Samples[File].AASNVs[Segment].append(AASNV)
                    Data = In.readline().rstrip()            
        with open('DVG_Reports_22Sept25/' + File + '_DVG.report.txt','r') as In:
            Data = In.readline()
            while Data:
                Segment, x, Freq = Data.split()
                #DVGs[Segment][n] = float(Freq[:-1])
                Samples[File].DVGs[Segment] = Freq
                Data = In.readline()    
        with open('IntraBED_22Sept25/' + File + '_ViReMa_comb_Recombination_Results.bed','r') as In:
            ##Fix Coords if InDels present
            LocalFixes = {i:{} for i in Segments}
            for Segment in Segments:
                if Samples[File].InDels[Segment]:
                    for InDel in Samples[File].InDels[Segment]:
                        ##InDel in format: (e.g.) 'A686-G'
                        data = InDel_regex.findall(InDel)
                        LocalFixes[Segment][int(data[1])] = int(f"{data[2][0]}{len(data[2])-1}")
                    Fix +=1
                else:
                    Nofix += 1
                    #pass ##No Adjustment necessary
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                Fuzz = FindFuzz(Data[8], Data[9])
                FromCoord = int(Data[1])
                ToCoord = int(Data[2])
                if LocalFixes[Segment]:
                    for FixCoord in LocalFixes[Segment]:
                        if FromCoord > FixCoord:
                            FromCoord -= LocalFixes[Segment][FixCoord]
                        else:
                            pass
                        if ToCoord > FixCoord:
                            ToCoord -= LocalFixes[Segment][FixCoord]
                        else:
                            pass
                Count = int(Data[4])
                Gap = max(int(Data[1]), int(Data[2])) - min(int(Data[1]), int(Data[2])) - 1
                NTs = Data[8] + "_" + Data[9]
                #if Data[5] == '+':
                if "Ins" not in Data[3]:
                    Event = str(FromCoord) + "_" + str(ToCoord) + "_" + str(len(Fuzz))
                    if Gap > 24:
                        if Event not in Events[Segment]:
                            Events[Segment][Event] = [0]*N
                            Events[Segment][Event][n] = Count
                        else:
                            Events[Segment][Event][n] = Count
                        Samples[File].Events[Segment][Event] = Count
                        Samples[File].EventsNTs[Segment][Event] = NTs
                        #FileList.append(File)
                    else:
                        if Event not in MicroEvents[Segment]:
                            MicroEvents[Segment][Event] = [0]*N
                            MicroEvents[Segment][Event][n] = Count
                        else:
                            MicroEvents[Segment][Event][n] = Count
                        Samples[File].MicroEvents[Segment][Event] = Count
                        Samples[File].MicroEventsNTs[Segment][Event] = NTs
                else:
                    ##INSERTION
                    Event = str(FromCoord) + "_" + str(ToCoord) + "_" + Data[3]
                    Samples[File].Insertions[Segment][Event] = Count
                    Samples[File].InsertionsNTs[Segment][Event] = NTs
                Data = In.readline()
        with open('uInDels_Sept25/' + File + '_ViReMa_comb_MicroRecombinations.bed','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                #print(Data)
                Data = Data.split()
                Segment = Data[0].split("_")[2]
                Fuzz = FindFuzz(Data[8], Data[9])
                FromCoord = int(Data[1])
                ToCoord = int(Data[2])
                if LocalFixes[Segment]:
                    for FixCoord in LocalFixes[Segment]:
                        if FromCoord > FixCoord:
                            FromCoord -= LocalFixes[Segment][FixCoord]
                        else:
                            pass
                        if ToCoord > FixCoord:
                            ToCoord -= LocalFixes[Segment][FixCoord]
                        else:
                            pass
                if "Ins" not in Data[3]:
                    Event = str(FromCoord) + "_" + str(ToCoord) + "_" + str(len(Fuzz))
                    Count = int(Data[4])
                    NTs = Data[8] + "_" + Data[9]
                    if Event not in MicroEvents[Segment]:
                        MicroEvents[Segment][Event] = [0]*N
                        MicroEvents[Segment][Event][n] = Count
                    else:
                        MicroEvents[Segment][Event][n] = Count
                    Samples[File].MicroEvents[Segment][Event] = Count
                    Samples[File].MicroEventsNTs[Segment][Event] = NTs
                else:
                    ##INSERTION
                    Event = str(FromCoord) + "_" + str(ToCoord) + "_" + Data[3]
                    Samples[File].Insertions[Segment][Event] = Count
                    Samples[File].InsertionsNTs[Segment][Event] = NTs
                Data = In.readline()
            
        with open('Fusions_Sept25/' + File + '_1.fastq.ViReMa_Virus_Fusions.BEDPE','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Fuzz = FindFuzz(Data[10], Data[11])
                FromSegment, ToSegment = Data[0].split("_")[2], Data[3].split("_")[2]
                FromDir, ToDir = Data[8], Data[9]
                FromCoord, ToCoord = int(Data[2]), int(Data[4])
                if LocalFixes[FromSegment]:
                    for FixCoord in LocalFixes[FromSegment]:
                        if FromCoord > FixCoord:
                            FromCoord -= LocalFixes[FromSegment][FixCoord]
                        else:
                            pass
                if LocalFixes[ToSegment]:
                    for FixCoord in LocalFixes[ToSegment]:
                        if ToCoord > FixCoord:
                            ToCoord -= LocalFixes[ToSegment][FixCoord]
                        else:
                            pass
                Event = FromSegment + FromDir + "_" + ToSegment + ToDir + ":" + str(FromCoord) + "_" + str(ToCoord) + "_" + str(len(Fuzz))
                Count = int(Data[7])
                NTs = Data[10], Data[11]
                if FromSegment == ToSegment: ##COPYBACK
                    Samples[File].CopyBacks[FromSegment][Event] = Count
                    Samples[File].CopyBacksNTs[FromSegment][Event] = NTs
                else:
                    Samples[File].Fusions[FromSegment][Event] = Count
                    Samples[File].FusionsNTs[FromSegment][Event] = NTs
                Data = In.readline()
        with open('Fusions_Sept25/' + File + '_2.fastq.ViReMa_Virus_Fusions.BEDPE','r') as In:
            Header = In.readline()
            Data = In.readline()
            while Data:
                Data = Data.split()
                Fuzz = FindFuzz(Data[10], Data[11])
                FromSegment, ToSegment = Data[0].split("_")[2], Data[3].split("_")[2]
                FromDir, ToDir = Data[8], Data[9]
                FromCoord, ToCoord = int(Data[2]), int(Data[4])
                if LocalFixes[FromSegment]:
                    for FixCoord in LocalFixes[FromSegment]:
                        if FromCoord > FixCoord:
                            FromCoord -= LocalFixes[FromSegment][FixCoord]
                        else:
                            pass
                if LocalFixes[ToSegment]:
                    for FixCoord in LocalFixes[ToSegment]:
                        if ToCoord > FixCoord:
                            ToCoord -= LocalFixes[ToSegment][FixCoord]
                        else:
                            pass
                Event = FromSegment + FromDir + "_" + ToSegment + ToDir + ":" + str(FromCoord) + "_" + str(ToCoord) + "_" + str(len(Fuzz))
                Count = int(Data[7])
                NTs = Data[10], Data[11]
                if FromSegment == ToSegment: ##COPYBACK
                    Samples[File].CopyBacks[FromSegment][Event] = Count
                    Samples[File].CopyBacksNTs[FromSegment][Event] = NTs
                else:
                    Samples[File].Fusions[FromSegment][Event] = Count
                    Samples[File].FusionsNTs[FromSegment][Event] = NTs
                Data = In.readline()
        for Segment in Segments:
            Samples[File].ReadCounts[Segment] = Samples[File].ReadCountsR1[Segment] + Samples[File].ReadCountsR2[Segment]
        n+=1
    except:
        FailFiles.add(File)
        print("Error with file: " + File)

print("Fix, NoFix = ", str(Fix), str(Nofix))

##Read in genotype from genoflu tsv file
#print("Compiling genotypes from File")
with open('genoflu_results_22Sept25.tsv','r') as In:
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
            SegmentGenotypes = Data[4].split()
            for i in SegmentGenotypes:
                Segment, SegmentGenotype = i.split(':')
                SegmentGenotype = SegmentGenotype.split(',')[0]
                Samples[Data[0]].SegmentGenotypes[Segment] = SegmentGenotype
                if SegmentGenotype not in AllSegmentGenotypes[Segment]:
                    AllSegmentGenotypes[Segment][SegmentGenotype] = 1
                else:
                    AllSegmentGenotypes[Segment][SegmentGenotype] += 1
        Data = In.readline()

##Read in taxonomy/grouping from tsv file
with open('File_Groupings.tsv','r') as In:
    Header = In.readline().split('\t')
    Data = In.readline().rstrip()
    while Data:
        Sample, Host_Tidied, Host_Group = Data.split('\t')
        Samples[Sample].Host_Group = Host_Group
        Samples[Sample].Host_Tidied = Host_Tidied
        Data = In.readline().rstrip()

##Calc Entropy JFreq
for Sample in Samples:
    Samples[Sample].SegmentJFreq = {i:{} for i in Segments}
    Samples[Sample].SegmentUFreq = {i:{} for i in Segments}
    Samples[Sample].SegmentFFreq = {i:{} for i in Segments}
    Samples[Sample].SegmentCPFreq = {i:{} for i in Segments}
    Samples[Sample].SegmentEntropy = {i:{} for i in Segments}
    for Segment in Segments:
        try:
            JFreq = sum(Samples[Sample].Events[Segment].values())/Samples[Sample].ReadCounts[Segment]
            UFreq = sum(Samples[Sample].MicroEvents[Segment].values())/Samples[Sample].ReadCounts[Segment]
            FFreq = sum(Samples[Sample].Fusions[Segment].values())/Samples[Sample].ReadCounts[Segment]
            CPFreq = sum(Samples[Sample].CopyBacks[Segment].values())/Samples[Sample].ReadCounts[Segment]
            Samples[Sample].SegmentJFreq[Segment] = JFreq * 10000
            Samples[Sample].SegmentUFreq[Segment] = UFreq * 10000
            Samples[Sample].SegmentFFreq[Segment] = FFreq * 10000
            Samples[Sample].SegmentCPFreq[Segment] = CPFreq * 10000
        except:
            Samples[Sample].SegmentJFreq[Segment] = 0.0
            Samples[Sample].SegmentUFreq[Segment] = 0.0
            Samples[Sample].SegmentFFreq[Segment] = 0.0
            Samples[Sample].SegmentCPFreq[Segment] = 0.0
        try: 
            H = ShannonEntropy(Samples[Sample].Events[Segment].values())
            Samples[Sample].SegmentEntropy[Segment] = H
        except:
            Samples[Sample].SegmentEntropy[Segment] = 0.0

Hosts = {}
Sources = {}
Types = {}
for Sample in Samples:
    if Samples[Sample].Host in Hosts:
        Hosts[Samples[Sample].Host] += 1
    else:
        Hosts[Samples[Sample].Host] = 1          
    if Samples[Sample].isolation_source in Sources:
        Sources[Samples[Sample].isolation_source] += 1
    else:
        Sources[Samples[Sample].isolation_source] = 1
    Samples[Sample].SampleSummary = Samples[Sample].Host.lower() + "_" + Samples[Sample].isolation_source.lower()
    if Samples[Sample].SampleSummary in Types:
        Types[Samples[Sample].SampleSummary] += 1
    else:
        Types[Samples[Sample].SampleSummary] = 1   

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
SaveAttrStr = ['SampleSummary',
               'VirusGenotype',
               'Host_Tidied',
               'Host_Group',]
SaveAttrDict = ['SegmentGenotypes',
                'SNVs',
                'AASNVs',
                'MVs',
                #'AAMVs',
                'ReadCounts',
                'DVGs']
SaveAttrDictHeader = []
for i in SaveAttrDict:
    [SaveAttrDictHeader.append(i + ":" + j) for j in Segments]
FinalHeader = MetaHeader + SaveAttrStr + SaveAttrDictHeader  

print("Writing out Final Report")
Out = open('FluDVG_Dataset_Report_Validate_Jun26.tsv', 'w')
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

###################################################  MAKE DATAFRAMES

EventsDF = {}
for Segment in Events:
    Event_ids = list(Events[Segment].keys())
    sparse_rows = [csr_matrix(Events[Segment][Event]) for Event in Event_ids]
    matrix = vstack(sparse_rows)  # shape: (n_samples, n_features)
    df = pd.DataFrame.sparse.from_spmatrix(matrix, index=Event_ids, columns=Files)
    EventsDF[Segment] = df
    
############################################# EXPORT DATA FOR FIGURES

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
           Hosts,
           Sources,
           Types]

print("Pickling all Data")
with open('FluDVG_FinalSamplesDict_Validate_Jun26.pkl', 'wb') as Out:
    pickle.dump(AllData, Out)
