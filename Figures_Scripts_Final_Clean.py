import re
import gzip
import math
import pickle
from itertools import combinations
import pandas as pd
import numpy as np
import random
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.patches as mpatches
import seaborn as sns
import matplotlib.colors as mcolors
from matplotlib.colors import TwoSlopeNorm
from scipy.sparse import csr_matrix
from scipy.stats import gaussian_kde
import umap
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

mpl.rcParams['font.family'] = 'Arial'
cigar_regex = re.compile(r"[^\W\d_]+|\d+")
Bases = ['A', 'C', 'G', 'T', 'N']
Segments = {'PB2': 2280,
            'PB1': 2274,
            'PA': 2151,
            'HA': 1704,
            'NP': 1497,
            'NA': 1410,
            'MP': 982,
            'NS': 838}

# Genot	PB2	    PB1	PA	HA	NP	    NA	    MP	NS
# B3.13	am2.2	am4	ea1	ea1	am8	    ea1	    ea1	am1.1
# D1.1	am24	ea3	am4	ea3	am13	am4N1	ea3	ea3
# D1.3	am24	ea3	am4	ea3	am13	ea3	    ea3	ea3

def ExtractRefFASTA(File):
    Reference = {}
    with open(File,'r') as FASTAIN:
        for line in FASTAIN:
            if line[0] == '>':
                Name = line.split("|")[0][1:]
                Temp = []
            else:
                Temp.append(line.rstrip())
                Gene = "".join(Temp)
                Reference[Name] = Gene
    return Reference
Reference = ExtractRefFASTA('BaseRef.fasta')

class MetaData(object):
    def __init__(self, Header, line):
        # Ensure the number of attributes matches the number of values
        if len(Header) != len(line):
            raise ValueError("Number of attributes and values must match.")
        for attribute, value in zip(Header, line):
            setattr(self, attribute, value)
        self.DVGs = {i:0 for i in Segments}
        self.SNVs = {i:[] for i in Segments}
        self.AASNVs = {i:[] for i in Segments}
        self.MVs = {i:{} for i in Segments}
        self.AAMVs = {i:{} for i in Segments}
        self.Events = {i:{} for i in Segments} 
        self.MicroEvents = {i:{} for i in Segments} 
        self.CopyBacks = {i:{} for i in Segments}
        self.Fusions = {i:{} for i in Segments}
        self.SegmentGenotypes = {i:{} for i in Segments} 
        self.ReadCounts = {i:0 for i in Segments} 
        self.ReadCountsR1 = {i:0 for i in Segments} 
        self.ReadCountsR2 = {i:0 for i in Segments} 
        self.SegmentJFreq = {i:{} for i in Segments} 
        self.SegmentEntropy = {i:{} for i in Segments} 
    def __str__(self):
        return self.Name

#####PICKLE IN DATA FROM COMPILATION SCRIPT
with gzip.open('FluDVG_FinalSamplesDict_23Oct25.pkl.gz', 'rb') as Out:
    Samples, Files, N, DVGs, SNVs, MVs, EventsDF, MicroEvents, AllVirusGenotypes, AllSegmentGenotypes, Hosts, Sources, Types = pickle.load(Out)

###### MERGED OVERLAPPING FUZZY RECOMBINATION JUNCTIONS - NEW AUGUST
class MergableEvent(object):
    def __init__(self, Key):
        [Start, Stop, Fuzz] = [int(i) for i in Key.split("_")]
        self.MinStart = Start - math.ceil(Fuzz/2)
        self.MaxStart = Start + math.floor(Fuzz/2)
        self.MinStop = Stop - math.ceil(Fuzz/2) ###NEED TO REVISE AND VALIDATE
        self.MaxStop = Stop + math.floor(Fuzz/2)  ###NEED TO REVISE AND VALIDATE
        self.Length = Stop - Start - 1
        self.NewAnno = ''.join([str(self.MinStart), "-", str(self.MaxStart),
                                "^",
                                str(self.MinStop), "-", str(self.MaxStop),
                                ":", 
                                str(self.Length)])
    
def MergeContents(Bucket, N, AllEvents):
    NewBucket = [inner.copy() for inner in Bucket[:N+1]]
    Curr = Bucket[N][0]
    CurrRange = range(AllEvents[Curr].MinStart, AllEvents[Curr].MaxStart)
    for TestEvent in Bucket[N+1:]:
        TestRange = range(AllEvents[TestEvent[0]].MinStart, AllEvents[TestEvent[0]].MaxStart)
        if any([i in TestRange for i in CurrRange]):
            NewBucket[N].append(TestEvent[0])
            NewMin = min(AllEvents[Curr].MinStart, AllEvents[TestEvent[0]].MinStart)
            NewMax = max(AllEvents[Curr].MaxStart, AllEvents[TestEvent[0]].MaxStart)
            CurrRange= range(NewMin, NewMax)
        else:
            NewBucket.append(TestEvent)
    return NewBucket

def MergeBucketMAIN(Bucket, AllEvents):
    n=0       
    CurrBucket = MergeContents(Bucket, n, AllEvents)
    n+=1
    while True: 
        if len(CurrBucket) <= n:
            break
        CurrBucket = MergeContents(CurrBucket, n, AllEvents)
        n+=1
    return CurrBucket

MergeOutputKeys = {i:{} for i in Segments}
MergedEventsDF = {i:{} for i in Segments}
for Segment in EventsDF:
    Keys = list(EventsDF[Segment].index)
    AllEvents = {}
    LengthBuckets = {}
    MergedBuckets = []   
    for Key in Keys:
        AllEvents[Key] = MergableEvent(Key)
    for Key in AllEvents:
        if AllEvents[Key].Length not in LengthBuckets:
            LengthBuckets[AllEvents[Key].Length] = []
        else:
            pass
        LengthBuckets[AllEvents[Key].Length].append([Key])
    for Group in LengthBuckets:
        Temp = LengthBuckets[Group]
        MergedOut = MergeBucketMAIN(Temp, AllEvents)
        [MergedBuckets.append(i) for i in MergedOut]
    ##Make new name here
    NamesOut = []
    for Group in MergedBuckets:
        if len(Group) > 1:
            StartMins = [AllEvents[i].MinStart for i in Group]
            StartMaxs = [AllEvents[i].MaxStart for i in Group]
            StopMins = [AllEvents[i].MinStop for i in Group]
            StopMaxs = [AllEvents[i].MaxStop for i in Group]
            NewAnno = ''.join([str(min(StartMins)), "-", str(max(StartMaxs)),
                                    "^",
                                    str(min(StopMins)), "-", str(max(StopMaxs)),
                                    ":", 
                                    str(AllEvents[Group[0]].Length)])
        else:
            NewAnno = AllEvents[Group[0]].NewAnno
        NamesOut.append(NewAnno)
        MergeOutputKeys[Segment][NewAnno] = Group
    #RowsOut = []
    df = EventsDF[Segment]
    pos = {k: i for i, k in enumerate(df.index)}
    row_inds = []
    col_inds = []
    data = []
    for g, rows in enumerate(MergedBuckets):
        for r in rows:
            row_inds.append(g)
            col_inds.append(pos[r])
            data.append(1)    
    mat = df.sparse.to_coo().tocsr()
    G = csr_matrix((data, (row_inds, col_inds)), shape=(len(MergedBuckets), mat.shape[0]), dtype=np.int64)
    merged_mat = (G @ mat).astype(np.int64)
    MergedEventsDF[Segment] = pd.DataFrame.sparse.from_spmatrix(merged_mat, index=NamesOut, columns=df.columns)
      
    
All_Groups = {}
for Sample in Samples:
    TempHost = Samples[Sample].Host_Group
    TempHost = TempHost.split(" (")[0]
    if TempHost not in All_Groups:
        All_Groups[TempHost] = 1
    else:
        All_Groups[TempHost] += 1
    if TempHost == 'Hoofed Ruminants':
        if 'milk' in Samples[Sample].Host_Tidied.lower() and 'individual' in Samples[Sample].Host_Tidied.lower():
            MasterGroup = 'Milk: Individual'
        elif 'milk' in Samples[Sample].Host_Tidied.lower():
            MasterGroup = 'Milk: Bulk'
        else:
            MasterGroup = 'Cattle'
    elif TempHost == 'Landfowl':
        if 'CHICKEN' in Samples[Sample].Host_Tidied or 'GALLUS' in Samples[Sample].Host_Tidied:
            MasterGroup = "Landfowl: Chickens"
        elif 'TURKEY' in Samples[Sample].Host_Tidied:
            MasterGroup = "Landfowl: Turkeys"
        else:
            MasterGroup = "Landfowl: Other"
    else:
        MasterGroup = TempHost
    Samples[Sample].MasterGroup = MasterGroup    

########## COLOUR KEYS      

Bases_colors = {
    'A': '#00A000',
    'T': '#E41A1C',
    'G': '#FFD700',
    'C': '#377EB8'}

Segment_colors = {
    'PB2':  "#DD4124",
    'PB1':  "#ED8B00",
    'PA':  "#EDD746",
    'HA':  "#003552",
    'NP':  "#0F85A0",
    'NA':  "#A4D0F4",
    'MP':  "#61599D",
    'NS':  "#EBAFAD"}

Genotype_colors = {
    'D1.3': '#56B4E9',
    'B3.13': '#E69F00',
    'D1.1': '#009E73',
    'A1': '#F0E442',
    'B1.1': '#0072B2',
    'C2.1': '#D55E00',
    'B2.1': '#CC79A7',
    'other': '#999999'}  ##okabe_ito

MasterGroup_colors = {
    "Cattle": "#264653",  # Dark Blue
    "Milk: Individual": "#a6cee3",  # blue (light sky)
    "Milk: Bulk": '#1f77b4', # blue (bold)
    "Landfowl: Turkeys": "#ff7f0e",  # orange (bold)
    "Landfowl: Chickens": "#fdb462",  # orange (Pastel1)
    "Landfowl: Other": "#ffe0b2",  # soft cream-peach
    "Cats": "#2ca02c",  # green
    "Waterfowl": "#d62728",  # red
    "Shorebirds": "#9467bd",  # purple
    "Owls": "#8c564b",  # brown
    "Hawks": "#e377c2",  # pink
    "Perching Birds": "#17becf",  # navy
    'other': '#999999'}

def add_genotype_legend(ax=None, group_colors=Genotype_colors, title="Genotype", loc="center left", bbox_to_anchor=(1, 0.5)):
    ax = ax or plt.gca()
    patches = [mpatches.Patch(color=color, label=group) for group, color in sorted(group_colors.items())]
    ax.legend(handles=patches, title=title, loc=loc, bbox_to_anchor=bbox_to_anchor)
    
def add_group_legend(ax=None, group_colors=MasterGroup_colors, title="Animal Group Legend", loc="center left", bbox_to_anchor=(1, 0.5)):
    ax = ax or plt.gca()
    patches = [mpatches.Patch(color=color, label=group) for group, color in sorted(group_colors.items())]
    ax.legend(handles=patches, title=title, loc=loc, bbox_to_anchor=bbox_to_anchor)  

def autopct_with_counts(pct, all_vals):
    total = sum(all_vals)
    count = int(round(pct * total / 100.0))
    return f"{pct:.1f}%\n({count})"

###############################################################################
##COHORT SUMMARY FIGURES    

MinCov = 100
ReqCov = {i:Segments[i]*MinCov/150 for i in Segments} ##Assumes average 150nt per read
for Sample in Samples:
    Samples[Sample].PassCovFilter = {i:'' for i in Segments}
    for Segment in Segments:
        if Samples[Sample].ReadCounts[Segment] > ReqCov[Segment]:
            Samples[Sample].PassCovFilter[Segment] = 'PassCov'
        else:
            Samples[Sample].PassCovFilter[Segment] = 'LowCov'
            
for Sample in Samples:
    if Samples[Sample].is_retracted == 'TRUE':
        for Segment in Segments:
            Samples[Sample].PassCovFilter[Segment] = 'Retracted'
    if 'Broad' in getattr(Samples[Sample], "Center Name"):
        for Segment in Segments:
            Samples[Sample].PassCovFilter[Segment] = 'Excluded'
            
Filts  = {'PassCov':0, 'LowCov':0,'Retracted':0,'Excluded':0}
for Sample in Samples:
    Reason = Samples[Sample].PassCovFilter['PB1']
    Filts[Reason] += 1

NormFactors = {i:{} for i in Segments}
for Sample in Samples:
    Samples[Sample].NormEvents  = {i:{} for i in Segments}
    for Segment in Segments:
        SegReadCount = Samples[Sample].ReadCounts[Segment]
        NormRatio = SegReadCount/10000
        NormFactors[Segment][Sample] = NormRatio
        for Event in Samples[Sample].Events[Segment]:
            NewCount = Samples[Sample].Events[Segment][Event]/NormRatio
            Samples[Sample].NormEvents[Segment][Event] = NewCount

Genotype_Counts = {i:0 for i in Genotype_colors}
for i in AllVirusGenotypes:
    if i in Genotype_Counts:
        Genotype_Counts[i] = AllVirusGenotypes[i]
    else:
        Genotype_Counts['other'] += AllVirusGenotypes[i]

def GenotypeSummaryPie(Labels=True):
    fig, ax = plt.subplots(figsize=(6,6))
    if Labels:
        wedges, texts, autotexts = ax.pie(
            Genotype_Counts.values(), 
            #labels=Genotype_colors.keys(), 
            colors=Genotype_colors.values(), 
            autopct=lambda pct: autopct_with_counts(pct, Genotype_Counts.values()),
            #autopct="%.1f%%", 
            startangle=90, 
            pctdistance=0.8, 
            textprops={'fontsize': 10, 'color': 'black'})
    else:
        wedges, texts = ax.pie(
             Genotype_Counts.values(), 
             colors=Genotype_colors.values(), 
             startangle=90)
    ax.axis("equal")  
    plt.title("Genotype Distribution", fontsize=14)
    plt.tight_layout()
    plt.show()
    
def GroupSummariesPerGenotype(Threshold=100, Labels=True):
    fig = plt.figure()
    plt.suptitle("Sample Source Distributions per Genotype ", fontsize=18)
    P=0
    for Genotype in Genotype_colors:
        P+=1
        ax = fig.add_subplot(2,4,P)
        N=0
        TempMaster = {i:0 for i in MasterGroup_colors}
        for Sample in Samples:
            if all([Samples[Sample].PassCovFilter[i] == 'PassCov' for i in Segments]):
                if Samples[Sample].VirusGenotype == Genotype and Genotype != 'other':
                    N+=1
                    try:
                        TempMaster[Samples[Sample].MasterGroup] += 1
                    except: 
                        TempMaster['other'] += 1
                elif Genotype == 'other' and Samples[Sample].VirusGenotype not in Genotype_colors:
                    N+=1
                    try:
                        TempMaster[Samples[Sample].MasterGroup] += 1
                    except: 
                        TempMaster['other'] += 1
            else:
                pass #low cov or excluded
        FiltMaster = {'other':0}
        for Group in TempMaster:
            #if TempMaster[Group] < Threshold or Group == 'other':
            if TempMaster[Group] < N/50 or Group == 'other':
                FiltMaster['other'] += TempMaster[Group]
            else:
                FiltMaster[Group] = TempMaster[Group]
        if Labels:
            wedges, texts, autotexts = ax.pie(
                FiltMaster.values(), 
                labels=FiltMaster.keys(), 
                colors=[MasterGroup_colors[Group] for Group in FiltMaster],
                autopct=lambda pct: autopct_with_counts(pct, FiltMaster.values()),
                #autopct="%.1f%%", 
                startangle=90, 
                pctdistance=0.8, 
                textprops={'fontsize': 12, 'color': 'black'}
            )
            plt.title(Genotype + " (N = " + str(Genotype_Counts[Genotype]) + ")", fontsize=14)

        else:
            wedges, texts = ax.pie(
                FiltMaster.values(), 
                #labels=FiltMaster.keys(), 
                colors=[MasterGroup_colors[Group] for Group in FiltMaster],
                #autopct=lambda pct: autopct_with_counts(pct, FiltMaster.values()),
                #autopct="%.1f%%", 
                startangle=90, 
                #pctdistance=0.8, 
                #textprops={'fontsize': 10, 'color': 'black'}
            )
        ax.axis("equal")  
    #plt.tight_layout()
    add_group_legend()
    plt.show()

###############################################################################
##Mapping Summaries
Cov1 = {i:Segments[i]*1/150 for i in Segments}
Cov100 = {i:Segments[i]*100/150 for i in Segments}
Cov1000 = {i:Segments[i]*1000/150 for i in Segments}

SummaryStatsCoverage = {j:{i:[0,0,0] for i in Genotype_Counts} for j in Segments}
for Sample in Samples:
    if Samples[Sample].VirusGenotype in Genotype_Counts:
        TempGenotype = Samples[Sample].VirusGenotype
    else:
        TempGenotype = 'other'
    for Segment in Segments:
        SummaryStatsCoverage[Segment][TempGenotype][0] += 1
        if Samples[Sample].ReadCounts[Segment] > Cov100[Segment]:
            SummaryStatsCoverage[Segment][TempGenotype][1] += 1
        if Samples[Sample].ReadCounts[Segment] > Cov1000[Segment]:
            SummaryStatsCoverage[Segment][TempGenotype][2] += 1

def ReadCountHist():
    fig = plt.figure()
    plt.suptitle("Read Count Histogram")
    P=0
    for Segment in Segments:
        P+=1
        ax1 = fig.add_subplot(2,4,P)
        TempBin = []
        for Sample in Samples:
            TempBin.append(Samples[Sample].ReadCounts[Segment])
        plt.hist(TempBin, bins=50, range=(0,100000))
        plt.text(10, 50, "N = " + str(len(TempBin)))
        ax1.axvline(Cov100[Segment], color='gray', linestyle='--', alpha=0.5)
        ax1.axvline(Cov1000[Segment], color='gray', linestyle='--', alpha=0.5)
        plt.title(Segment)
        
###############################################################################
## Recombination Rates Comparisons
    
def AllFreqStripPlotCohort():
    AllFreqs = []
    Freqs = ['JFreq', 'UFreq','CPFreq', 'FFreq']
    for Sample in Samples:
        for Segment in Segments:
            if Samples[Sample].PassCovFilter[Segment] == 'PassCov':
                Genotype = Samples[Sample].VirusGenotype
                if Genotype in Genotype_colors:
                    c = Genotype_colors[Genotype]
                else:
                    c = Genotype_colors['other']
                AllFreqs.append({
                    "Segment": Segment, 
                    "Freq": "JFreq",
                    "Val": Samples[Sample].SegmentJFreq[Segment],
                    "Color": c,
                    })
                AllFreqs.append({
                    "Segment": Segment, 
                    "Freq": "UFreq",
                    "Val": Samples[Sample].SegmentUFreq[Segment],
                    "Color": c,
                    })
                AllFreqs.append({
                    "Segment": Segment, 
                    "Freq": "CPFreq",
                    "Val": Samples[Sample].SegmentCPFreq[Segment],
                    "Color": c,
                    })
                AllFreqs.append({
                    "Segment": Segment, 
                    "Freq": "FFreq",
                    "Val": Samples[Sample].SegmentFFreq[Segment],
                    "Color": c,
                    })

    df = pd.DataFrame(AllFreqs)
    palette = dict(zip(df["Color"].unique(), df["Color"].unique()))
    P=0
    fig = plt.figure()
    for Segment in Segments:
        P+=1
        ax = fig.add_subplot(2,4,P)
        #for Freq in ['JFreq', 'CPFreq', 'FFreq', 'UFreq']:
        sns.stripplot(
            data=df[df["Segment"] == Segment],
            x="Freq",
            y="Val",
            hue="Color",
            palette=palette,
            #color="k",
            size=2,
            alpha=0.5,
            jitter=0.2,
            ax=ax,
            legend=False
        )
        ax.set_title(Segment)
        ax.set_xlabel("")
        ax.set_ylabel("Junctions/10000 Mapped Reads)")# if i % 4 == 0 else "")
        ax.tick_params(axis='x', rotation=45)
        ax.semilogy()
    add_genotype_legend()
    fig.suptitle("Freq per Segment and Genotype")
    plt.show()    

    P=0
    fig = plt.figure()
    for Freq in Freqs:
        P+=1
        ax = fig.add_subplot(1,4,P)
        #for Freq in ['JFreq', 'CPFreq', 'FFreq', 'UFreq']:
        sns.stripplot(
            data=df[df["Freq"] == Freq],
            x="Segment",
            y="Val",
            hue="Color",
            palette=palette,
            #color="k",
            size=2,
            alpha=0.5,
            jitter=0.2,
            ax=ax,
            legend=False
        )
        ax.set_title(Freq)
        ax.set_xlabel("Segment")
        ax.set_ylabel("Junctions/10000 Mapped Reads)")# if i % 4 == 0 else "")
        ax.tick_params(axis='x', rotation=45)
        ax.semilogy()
        ax.set_ylim(0.01, 10000)
    add_genotype_legend()
    fig.suptitle("Freq per Segment and Genotype")
    #plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.show()  
    
###############################################################################
## DVG Abundance Comparisons

def ScattersDVGvsRec():
    fig = plt.figure()       
    P=0
    for Segment in Segments:
        P+=1
        ax = fig.add_subplot(2,4,P)
        x = []
        y = []
        c = []
        for Sample in Samples:
            if '%' in Samples[Sample].DVGs[Segment]:
                DVGNess = float(Samples[Sample].DVGs[Segment][:-1])
                x.append(DVGNess)
                y.append(Samples[Sample].SegmentJFreq[Segment])
                if Samples[Sample].VirusGenotype in Genotype_colors:
                    c.append(Genotype_colors[Samples[Sample].VirusGenotype])
                else:
                    c.append(Genotype_colors['other'])
            else:
                pass
        ax.scatter(y,x,color=c, alpha=0.5)
        ax.set_xscale('log', base=2)
        #plt.semilogx()
        plt.title(Segment)
        if P in [5,6,7,8]:
            ax.set_xlabel("JFreq (Recs/10000 reads)")
        if P in [1,5]:
            ax.set_ylabel("DVG abundance %")
 
####  SITE ANALYSES

def NucleotideJuncByHost(LocalSegments=Segments, Range=20, MaxFuzz=20, ByCount=True, Genotypes=Genotype_colors, Min=3, EventMaxPen=10000):
    Counts = {i:{} for i in MasterGroup_colors}
    Proportions = {i:{} for i in MasterGroup_colors}
    Counts['All'] = {}
    Proportions['All'] = {}
    for MasterGroup in MasterGroup_colors:
        Counts[MasterGroup]['Donor'] = {Base:np.zeros(Range*2) for Base in Bases}
        Counts[MasterGroup]['Acceptor'] = {Base:np.zeros(Range*2) for Base in Bases}
        Proportions[MasterGroup]['Donor'] = {Base:np.zeros(Range*2) for Base in Bases}
        Proportions[MasterGroup]['Acceptor'] = {Base:np.zeros(Range*2) for Base in Bases}
        
    Counts['All']['Donor'] = {Base:np.zeros(Range*2) for Base in Bases}
    Counts['All']['Acceptor'] = {Base:np.zeros(Range*2) for Base in Bases}
    Proportions['All']['Donor'] = {Base:np.zeros(Range*2) for Base in Bases}
    Proportions['All']['Acceptor'] = {Base:np.zeros(Range*2) for Base in Bases}
    N={i:0 for i in MasterGroup_colors}
    N['All'] = 0
    LocalEvents={i:{j:{} for j in Segments} for i in MasterGroup_colors}
    for Sample in Samples:
        if Samples[Sample].MasterGroup in MasterGroup_colors:
            MasterGroup = Samples[Sample].MasterGroup
        else:
            MasterGroup = 'other'
        for Segment in LocalSegments:
            if Samples[Sample].VirusGenotype in Genotypes and Samples[Sample].PassCovFilter[Segment] == 'PassCov':
                for Event in Samples[Sample].EventsNTs[Segment]:
                    Fuzz = int(Event.split("_")[-1])
                    DonorSeq, AcceptorSeq = Samples[Sample].EventsNTs[Segment][Event].split("_")
                    if Fuzz <= MaxFuzz:# and len(DonorSeq) == 41:
                        DonorSeq = ''.join(DonorSeq.split("|"))
                        AcceptorSeq = ''.join(AcceptorSeq.split("|"))
                        if ByCount == True:
                            if Event not in LocalEvents[MasterGroup][Segment]:
                                LocalEvents[MasterGroup][Segment][Event] = 1
                            else:
                                LocalEvents[MasterGroup][Segment][Event] += 1
                            if LocalEvents[MasterGroup][Segment][Event] < EventMaxPen:
                                for Coord, Base in enumerate(DonorSeq):
                                    Counts[MasterGroup]['Donor'][Base][Coord] += Samples[Sample].Events[Segment][Event]
                                    Counts['All']['Donor'][Base][Coord] += Samples[Sample].Events[Segment][Event]
                                for Coord, Base in enumerate(AcceptorSeq):
                                    Counts[MasterGroup]['Acceptor'][Base][Coord] += Samples[Sample].Events[Segment][Event]
                                    Counts['All']['Acceptor'][Base][Coord] += Samples[Sample].Events[Segment][Event]
                                N[MasterGroup] += Samples[Sample].Events[Segment][Event]
                                N['All'] += Samples[Sample].Events[Segment][Event]
                            else:
                                print(Event)
                                #pass ##prevents bias towards highly penetrant events
                        else:
                            if Samples[Sample].Events[Segment][Event] >= Min:
                                if Event not in LocalEvents[MasterGroup][Segment]:
                                    LocalEvents[MasterGroup][Segment][Event] = 1
                                else:
                                    LocalEvents[MasterGroup][Segment][Event] += 1
                                if LocalEvents[MasterGroup][Segment][Event] < EventMaxPen:
                                    for Coord, Base in enumerate(DonorSeq):
                                        Counts[MasterGroup]['Donor'][Base][Coord] += 1
                                        Counts['All']['Donor'][Base][Coord] += 1
                                    for Coord, Base in enumerate(AcceptorSeq):
                                        Counts[MasterGroup]['Acceptor'][Base][Coord] += 1
                                        Counts['All']['Acceptor'][Base][Coord] += 1
                                    N[MasterGroup] += 1
                                    N['All'] += 1
                                else:
                                    print(Event)#pass
                    else:
                        pass
            else:
                pass
    for MasterGroup in MasterGroup_colors:
        for Side in Counts[MasterGroup]:
            for Base in Bases:
                Proportions[MasterGroup][Side][Base] = Counts[MasterGroup][Side][Base]/N[MasterGroup]
    for Base in Bases:
        Proportions['All']['Donor'][Base] = Counts['All']['Donor'][Base]/N['All']
        Proportions['All']['Acceptor'][Base] = Counts['All']['Acceptor'][Base]/N['All']

    RefNTs = {i:0 for i in Bases}
    n=0
    for Segment in Segments:
        for Base in Reference[Segment]:
            RefNTs[Base] += 1
            n+=1
    for Base in Bases:
        RefNTs[Base] = RefNTs[Base]/n
    return Counts, Proportions, RefNTs, N, LocalEvents

def PlotNTFreqBasesperHost(Counts, RefNTs, Hosts=MasterGroup_colors, Range=10):
    fig = plt.figure()
    #plt.suptitle(Genotype + ". Segments: " + ', '.join([i for i in LocalSegments]))
    P=0
    for Host in Hosts:
        for Side in ['Donor', 'Acceptor']:
            P+=1
            ax1 = fig.add_subplot(2,len(Hosts),P)
            ax1.axvline(x = Range - 0.5, linewidth=1, color='r', linestyle='--')
            xticks = [i for i in range(-Range, Range+1, 2) if i != 0]
            xtickspositions = [i for i in range(0, Range, 2)] + [i for i in range(Range+1, Range*2+1, 2)]
            ax1.set_xticks(xtickspositions, xticks)
            #ax1.axhspan(0, RefNTs[Base], facecolor = '0.5', alpha = 0.3)
            ax1.set_title(Host + ": " + Side)
            ax1.set_ylim(0,0.5)
            for Base in Bases[:-1]:
                ax1.plot(range(Range*2), Counts[Host][Side][Base][20-Range:20+Range], color=Bases_colors[Base])
            if P in [5,6,7,8]:
                ax1.set_xlabel("Coordinate Relative to Junction Site")
            if P in [1,5]:
                ax1.set_ylabel("Relative Nucleotide Frequency at Coordinate")

def FuzzHistogram(Genotype=None):
    FuzzRange = {i:[0]*25 for i in Segments}
    for Sample in Samples:
        for Segment in Segments:
            for Event in Samples[Sample].Events[Segment]:
                Fuzz = int(Event.split("_")[-1])
                Count = Samples[Sample].Events[Segment][Event]
                #FuzzRange[Segment][Fuzz] += Count
                FuzzRange[Segment][Fuzz] += 1
    #return FuzzRange
    fig = plt.figure()
    P=0
    for Segment in Segments:
        P+=1
        ax1 = fig.add_subplot(2,4,P)
        ax1.bar(range(0,25), FuzzRange[Segment])
        N=sum(FuzzRange[Segment])
        SynFuzz = MakeSyntheticFuzzArray(Segment, N)
        ax1.plot(SynFuzz, color='r')
        plt.text(0.5, 0.8, "N = " + str(N), fontsize=16, transform=ax1.transAxes, ha="left", va="top")
        plt.title(Segment, fontsize=16)
        if P in [5,6,7,8]:
            ax1.set_xlabel("Length of microhomology (nts)", fontsize=16)
        if P in [1,5]:
            ax1.set_ylabel("Frequency of events discovered", fontsize=16)
        
def FindFuzz(DonorSeq, AcceptorSeq):
        ##Var from ViReMa_Compilation Module
        ##Relies on accuracy of Seq reporting in BED12 file from ViReMa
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

def MakeSyntheticFuzzArray(Segment, Iterations, MaxFuzz=25):
    Synarray = [0]*MaxFuzz
    for i in range(Iterations):
        RandomFrom = random.randint(25, Segments[Segment] - 25)
        RandomTo = random.randint(25, Segments[Segment] - 25)
        if RandomTo != RandomFrom:
            RandomDonorSeq = Reference[Segment][RandomFrom-MaxFuzz:RandomFrom+MaxFuzz]
            RandomDonorSeq = RandomDonorSeq[:MaxFuzz] + "|" + RandomDonorSeq[MaxFuzz:]
            RandomAcceptorSeq = Reference[Segment][RandomTo-MaxFuzz:RandomTo+MaxFuzz]
            RandomAcceptorSeq = RandomAcceptorSeq[:MaxFuzz] + "|" + RandomAcceptorSeq[MaxFuzz:] 
            SynFuzz = len(FindFuzz(RandomDonorSeq, RandomAcceptorSeq))
            Synarray[SynFuzz] += 1
    return Synarray

#########ENRICHMENT ANALYSES

def group_summaries(arr):
    arr = np.asarray(arr, dtype=float)
    nz = arr[arr > 0]
    det = 0.0 if arr.size == 0 else (nz.size)

    med_all = float(np.median(arr)) if arr.size else np.nan
    med_nz  = float(np.median(nz))  if nz.size  else np.nan
    return {
        "n": int(arr.size),
        "det_freq": det,
        "median_all": med_all,
        "median_nonzero": med_nz,
    }

def get_group_label(sample, GroupBy="VirusGenotype", CustomGroups=None):
    """
    Defines which comparison group a sample belongs to.
    If CustomGroups is provided, it overrides GroupBy.
    """
    if CustomGroups is not None:
        for group_name, rules in CustomGroups.items():
            genotype_ok = (
                "Genotypes" not in rules
                or sample.VirusGenotype in rules["Genotypes"]
            )
            master_ok = (
                "Master_Groups" not in rules
                or sample.MasterGroup in rules["Master_Groups"]
            )
            if genotype_ok and master_ok:
                return group_name
        return None
    return getattr(sample, GroupBy)


def GlobalEnrichmentAnalysis(Segment, Genotypes=None, Master_Groups=None, GroupBy="VirusGenotype", 
                             CustomGroups=None, alpha_kw=0.01,  MinSamples=10):

    CurrDF = MergedEventsDF[Segment] / pd.Series(NormFactors[Segment])
    SelectedSamples = []
    sample_to_condition = {}

    for s in CurrDF.columns:
        sample = Samples[s]
        if sample.PassCovFilter[Segment] != 'PassCov':
            continue
        if Genotypes is not None and sample.VirusGenotype not in Genotypes:
            continue
        if Master_Groups is not None and sample.MasterGroup not in Master_Groups:
            continue
        if sample.SegmentJFreq[Segment] <= 2:
            continue

        group_label = get_group_label(
            sample,
            GroupBy=GroupBy,
            CustomGroups=CustomGroups
        )
        if group_label is None:
            continue
        SelectedSamples.append(s)
        sample_to_condition[s] = group_label

    SelectedDF = CurrDF[SelectedSamples]
    # Remove features detected in fewer than MinSamples total samples
    mask = (SelectedDF != 0).sum(axis=1) >= MinSamples
    SelectedDF = SelectedDF.loc[mask, :]
    samples = SelectedDF.columns.to_list()
    X = SelectedDF.to_numpy()
    feats = SelectedDF.index.to_list()

    print("Number of selected samples:", len(samples))
    print("Number of features to compare:", len(feats))

    # Build group indices
    conds = {}
    for j, s in enumerate(samples):
        c = sample_to_condition[s]
        conds.setdefault(c, []).append(j)

    cond_list = sorted(conds.keys())
    cond_idx = {
        c: np.array(idxs, dtype=int)
        for c, idxs in conds.items()
    }

    print("\nGroups being compared:")
    for c in cond_list:
        sample_names = [samples[i] for i in cond_idx[c]]
        print(f"{c}: n={len(sample_names)}")
        print("   ", ", ".join(sample_names[:5]),
              "..." if len(sample_names) > 5 else "")

    if len(cond_list) < 2:
        raise ValueError("Fewer than two comparison groups found.")

    # Kruskal-Wallis
    kw_stats = []
    kw_pvals = []

    for i in range(X.shape[0]):
        if i % 1000 == 0:
            print("KW:", i)

        row = X[i, :]

        groups = []
        for c in cond_list:
            vals = row[cond_idx[c]]
            vals = vals[np.isfinite(vals)]
            groups.append(vals)

        try:
            H, p = kruskal(*groups)
        except Exception:
            H, p = 0, 1.0

        kw_stats.append(H)
        kw_pvals.append(p)

    kw_df = pd.DataFrame({
        "kw_H": kw_stats,
        "kw_p": kw_pvals,
    }, index=feats)

    kw_df["kw_q"] = multipletests(
        kw_df["kw_p"].values,
        method="fdr_bh"
    )[1]

    # Pairwise MWU
    pairs = list(combinations(cond_list, 2))
    mwu_rows = {}

    for i, feat in enumerate(feats):
        if i % 1000 == 0:
            print("MWU:", i)

        row = X[i, :]
        mwu_rows[feat] = {}

        # Group summaries
        for g in cond_list:
            vals = row[cond_idx[g]]
            vals = vals[np.isfinite(vals)]

            summary = group_summaries(vals)
            mean_nz = vals[vals > 0].mean() if np.any(vals > 0) else np.nan

            mwu_rows[feat][f"{g}_det"] = summary["det_freq"]
            mwu_rows[feat][f"{g}_mean"] = mean_nz

        # Pairwise tests
        for a, b in pairs:
            Test = f"{a}_vs_{b}"
            xa = row[cond_idx[a]]
            xb = row[cond_idx[b]]
            xa = xa[np.isfinite(xa)]
            xb = xb[np.isfinite(xb)]
            A_detected = np.sum(xa > 0)
            B_detected = np.sum(xb > 0)

            if A_detected >= MinSamples and B_detected >= MinSamples:
                xa_nz = xa[xa > 0]
                xb_nz = xb[xb > 0]
                U, p = mannwhitneyu(
                    xa_nz,
                    xb_nz,
                    alternative="two-sided",
                    method="auto"
                )

                FCmean = xa_nz.mean() / xb_nz.mean()

            else:
                U, p = np.nan, 1.0
                FCmean = np.nan

            mwu_rows[feat][f"U:{Test}"] = U
            mwu_rows[feat][f"p:{Test}"] = p
            mwu_rows[feat][f"FoldChange_nz:{Test}"] = FCmean
    mwu_df = pd.DataFrame.from_dict(mwu_rows, orient="index")

    # FDR correction for each pairwise comparison
    for a, b in pairs:
        Test = f"{a}_vs_{b}"
        pcol = f"p:{Test}"
        qcol = f"q:{Test}"
        mwu_df[qcol] = multipletests(
            mwu_df[pcol].values,
            method="fdr_bh"
        )[1]
    return kw_df, mwu_df

def EnrichmentVolcanoPlots3Way(Dict, Segments=Segments, alpha=0.5, FC=1.5, padj=0.05, Labels=False):
    offsetmulti = 1.1
    padj = -np.log10(padj)
    CF = FC**-1
    Comparisons = [Dict['PB1'][1].columns[6][2:], 
                   Dict['PB1'][1].columns[9][2:], 
                   Dict['PB1'][1].columns[12][2:]]
    SavedLabels = {i:{} for i in Comparisons}
    
    fig = plt.figure()
    P=0
    for Comparison in Comparisons:
        P+=1
        ax = fig.add_subplot(1,3,P)
        ax.axhline(y=padj, linestyle='--', alpha=alpha, c='k', zorder=1)
        ax.axvline(x=FC, linestyle='--', alpha=alpha, c='k', zorder=1)
        ax.axvline(x=FC**-1, linestyle='--', alpha=alpha, c='k', zorder=1)
        for Segment in Segments:
            labels = Dict[Segment][1].index
            xs = Dict[Segment][1]["FoldChange_nz:" + Comparison]
            ys = -np.log10(Dict[Segment][1]['q:' + Comparison])
            ax.scatter(xs,ys,c=Segment_colors[Segment], label=labels, alpha=alpha, zorder=3)
            sig = (ys > padj) & (xs > FC)
            for x, y, label in zip(xs[sig], ys[sig], labels[sig]):
                SavedLabels[Comparison][Segment + "#" + label] = [x,y]
                label = Segment + "#" + label
                if Labels:
                    if label in Labels:
                        ax.text(x*offsetmulti, y, str(label), fontsize=8, zorder=4, ha='left')
                else:
                        ax.text(x*offsetmulti, y, str(label), fontsize=8, zorder=4, ha='left')
            sig = (ys > padj) & (xs < CF)
            for x, y, label in zip(xs[sig], ys[sig], labels[sig]):
                SavedLabels[Comparison][Segment + "#" + label] = [x,y]
                label = Segment + "#" + label
                if Labels:
                    if label in Labels:
                        ax.text(x*offsetmulti, y, str(label), fontsize=8, zorder=4, ha='left')
                else:
                        ax.text(x*offsetmulti, y, str(label), fontsize=8, zorder=4, ha='left')
        ax.semilogx()
        ax.set_xlim(0.01, 100)
        ax.set_ylabel("p-adj (-log10)")
        ax.set_xlabel("Fold Change")
        ax.set_title(Comparison)
    
    handles = [mpatches.Patch(color=color, label=segment, alpha=alpha) for segment, color in Segment_colors.items()]
    ax.legend(handles=handles, title="Segment")
    
    return SavedLabels

def MultiDVGPlotMerged(MasterGroups, Genotypes, Targets, ByGenotype, Title,
    *,                       # --- ridgeline controls below ---
    add_ridgeline=True,
    ridge_min_points=5,      # minimum points per (feature, group) to draw a ridge
    ridge_bw_adjust=1.0,     # KDE bandwidth multiplier (<1 sharper, >1 smoother)
    ridge_alpha=0.5,        # fill alpha for ridges
    ridge_edge_lw=0.8,       # ridge edge linewidth (0 hides edge)
    ridge_full_violin=False, # True = symmetric, False = half (to the right)
    ridge_clip_q=(0.0001, 0.9999)# trim extreme tails in log10 space
):
    TargetDVGs = {}
    ##Taget is "[Segment]#[Annotation]"
    for Target in Targets:
        TargetDVGs[Target] = {}
        if ByGenotype:
            Groups = Genotypes
            for Group in Groups:
                TargetDVGs[Target][Group] = []
            for Sample in Samples:
                if Samples[Sample].VirusGenotype in Genotypes and Samples[Sample].MasterGroup in MasterGroups:
                    Segment, Annotation = Target.split("#")
                    OldAnnos = MergeOutputKeys[Segment][Annotation]
                    TargetDVGJFreq = 0.01  # small baseline >0 for log handling downstream
                    for OldTarget in OldAnnos:
                        if OldTarget in Samples[Sample].Events[Segment]:
                            TargetDVGCount = Samples[Sample].Events[Segment][OldTarget]
                            FileDepth = Samples[Sample].ReadCounts[Segment]
                            TargetDVGJFreq += (TargetDVGCount / FileDepth) * 10000
                    if Samples[Sample].VirusGenotype in Genotype_colors:
                        TargetDVGs[Target][Samples[Sample].VirusGenotype].append([TargetDVGJFreq, Samples[Sample].MasterGroup])
                    else:
                        TargetDVGs[Target]['other'].append([TargetDVGJFreq, Samples[Sample].MasterGroup])
                else:
                    pass
        else:
            Groups = MasterGroups
            for Group in Groups:
                TargetDVGs[Target][Group] = []
            for Sample in Samples:
                if Samples[Sample].VirusGenotype in Genotypes and Samples[Sample].MasterGroup in MasterGroups:
                    Segment, Annotation = Target.split("#")
                    OldAnnos = MergeOutputKeys[Segment][Annotation]
                    TargetDVGJFreq = 0.01
                    for OldTarget in OldAnnos:
                        if OldTarget in Samples[Sample].Events[Segment]:
                            TargetDVGCount = Samples[Sample].Events[Segment][OldTarget]
                            FileDepth = Samples[Sample].ReadCounts[Segment]
                            TargetDVGJFreq += (TargetDVGCount / FileDepth) * 10000
                    if Samples[Sample].MasterGroup in MasterGroup_colors:
                        if Samples[Sample].VirusGenotype in Genotype_colors:
                            TargetDVGs[Target][Samples[Sample].MasterGroup].append([TargetDVGJFreq, Samples[Sample].VirusGenotype])
                        else:
                            TargetDVGs[Target][Samples[Sample].MasterGroup].append([TargetDVGJFreq, 'other'])
                    else:
                        if Samples[Sample].VirusGenotype in Genotype_colors:
                            TargetDVGs[Target]['other'].append([TargetDVGJFreq, Samples[Sample].VirusGenotype])
                        else:
                            TargetDVGs[Target]['other'].append([TargetDVGJFreq, 'other'])
                else:
                    pass
                    
    feature_names = list(TargetDVGs.keys())
    n_features = len(TargetDVGs)
    n_groups = len(Groups)

    group_width = 0.8
    box_width = group_width / max(n_groups, 1)
    offsets = np.linspace(-group_width/2 + box_width/2, group_width/2 - box_width/2, n_groups)

    fig, ax = plt.subplots(figsize=(max(8, n_features * 1.5), 6))
    plt.title(Title)
    # --- helper to draw one ridgeline (half- or full-violin) for a vector of y-values at x0 ---
    def draw_ridge(yvals, x0, color):
        y = np.asarray(yvals, dtype=float)
        # remove zeros and pseudo-zeros (≤0.01 by default)
        y = y[(y > 0.01) & np.isfinite(y)]
        if y.size < ridge_min_points:
            return
        logy = np.log10(y)
        lo = np.quantile(logy, ridge_clip_q[0])
        hi = np.quantile(logy, ridge_clip_q[1])
        if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
            return
        grid = np.linspace(lo, hi, 256)
        kde = gaussian_kde(logy)
        kde.covariance_factor = lambda: kde.scotts_factor() * ridge_bw_adjust
        kde._compute_covariance()
        dens = kde(grid)
        if dens.max() <= 0:
            return
        dens = dens / dens.max()  # normalize peak to 1

        # ridge horizontal extent, proportional to the category slot
        max_width = box_width * 0.9
        if ridge_full_violin:
            x_left  = x0 - max_width * dens
            x_right = x0 + max_width * dens
        else:
            x_left  = np.full_like(dens, x0)
            x_right = x0 + max_width * dens

        y_grid = 10 ** grid  # back to data scale for log axis
        xs_poly = np.concatenate([x_left,  x_right[::-1]])
        ys_poly = np.concatenate([y_grid, y_grid[::-1]])

        ax.fill(xs_poly, ys_poly,
                facecolor=color,
                edgecolor=color if ridge_edge_lw > 0 else "none",
                linewidth=ridge_edge_lw,
                alpha=ridge_alpha,
                zorder=1.5)  # behind points

    for f_idx, feature in enumerate(TargetDVGs):
        for g_idx, group in enumerate(Groups):
            vals = TargetDVGs[feature].get(group, [])
            arr = np.asarray(vals)
            if arr.size == 0:
                continue
            if arr.ndim == 1 and arr.shape[0] == 2:
                arr = arr.reshape(1, 2)
            yvals = arr[:, 0].astype(float)
            EventN = len(yvals)
            EventM = len([i for i in yvals if i > 0.01])
            labels = arr[:, 1]
            xpos = f_idx + offsets[g_idx]   # make sure offsets length matches groups_iter
    
            # pick ridge color by group
            if ByGenotype:
                ridge_color = Genotype_colors[group]
            else:
                ridge_color = MasterGroup_colors[group]
            draw_ridge(yvals, xpos, ridge_color)
    
            jitter = np.random.normal(loc=0, scale=0.01, size=len(yvals))
    
            if ByGenotype:
                point_colors = [Genotype_colors[i] if i in Genotype_colors else Genotype_colors['other'] for i in labels]
            else:
                point_colors = [MasterGroup_colors[i] if i in MasterGroup_colors else MasterGroup_colors['other'] for i in labels]
    
            ax.scatter(xpos + jitter, yvals, s=9, c=point_colors, alpha=0.75, zorder=2.5, edgecolors='none')
            ax.text(xpos, 0.0225, "(" + str(EventM) + "/" + str(EventN) + ")", fontsize=10)
            ax.text(xpos, 0.03, str(round(EventM*100/EventN, 1)) + "%", fontsize=10)
    x_labels = []
    x_positions = []
    top_y = ax.get_ylim()[1] if len(ax.lines) or len(ax.collections) else 1.0
    for f_idx, feature_name in enumerate(feature_names):
        for g_idx, group in enumerate(Groups):
            xpos = f_idx + offsets[g_idx]
            x_positions.append(xpos)
            x_labels.append(group)
        # feature label above the group block
        ax.text(f_idx, top_y * 1.05, feature_name,
                ha='center', va='bottom', fontsize=10)

    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, rotation=45, ha='right')
    ax.set_xlabel('DVG Coordinates', fontsize=20)
    ax.set_ylabel('Event freq per 10000 reads', fontsize=20)

    for i in range(1, len(feature_names), 1):
        ax.axvline(x=i - 0.5, color='gray', linestyle='--', alpha=0.1, zorder=0)

    plt.semilogy()
    plt.tight_layout()
    plt.show()

###############################################################################

def MakeFoldChangeHeatMapStacked(
        Dict,
        Segments=Segments,
        padj=0.05,
        FCcap=4,
        cmap='RdBu_r',
        row_height=0.04,      # smaller = thinner rows
        panel_width=4.2,      # wider columns
        min_fig_height=3.0,
        spacer_rows=2,        # blank rows between segments
        show_segment_labels=True,
        show_feature_names=False,
        bad_color='white'):
    
    prepared = {}
    for Segment in Segments:

        try:
            kw_df, mwu_df = Dict[Segment]
        except:
            print(f"{Segment}: skipped; expected Dict[segment] = [(kw_df, mwu_df)]")
            continue

        if mwu_df is None or mwu_df.empty:
            continue

        fc_cols = [c for c in mwu_df.columns if c.startswith("FoldChange_nz:")]
        if len(fc_cols) == 0:
            print(f"{Segment}: no FoldChange_nz columns")
            continue

        comparisons = [c.replace("FoldChange_nz:", "") for c in fc_cols]
        q_cols = ["q:" + comparison for comparison in comparisons]

        valid = [i for i, q in enumerate(q_cols) if q in mwu_df.columns]
        fc_cols = [fc_cols[i] for i in valid]
        q_cols = [q_cols[i] for i in valid]
        comparisons = [comparisons[i] for i in valid]

        if len(fc_cols) == 0:
            continue

        common = mwu_df.index.intersection(kw_df.index)

        mwu = mwu_df.loc[common].copy()
        kw = kw_df.loc[common].copy()

        qmat = mwu[q_cols].astype(float)
        keep = (qmat <= padj).any(axis=1)

        mwu = mwu.loc[keep]
        kw = kw.loc[keep]
        qmat = qmat.loc[keep]

        if len(mwu) == 0:
            continue

        # order within segment
        order = kw["kw_H"].sort_values(ascending=False).index

        mwu = mwu.loc[order]
        kw = kw.loc[order]
        qmat = qmat.loc[order]

        FC = mwu[fc_cols].astype(float).copy()
        FC[FC <= 0] = np.nan

        log2FC = np.log2(FC)

        # mask nonsignificant cells
        log2FC.values[qmat.values > padj] = np.nan
        prepared[Segment] = {
            "FC": FC,
            "log2FC": log2FC,
            "q": qmat,
            "kw_H": kw["kw_H"],
            "comparisons": comparisons
        }

    plot_segments = [s for s in Segments if s in prepared]

    if len(plot_segments) == 0:
        print("No significant events to plot.")
        return None, prepared

    # ------------------------------------------------------------
    # Check comparison consistency
    # ------------------------------------------------------------
    ref_comparisons = prepared[plot_segments[0]]["comparisons"]

    for s in plot_segments[1:]:
        if prepared[s]["comparisons"] != ref_comparisons:
            raise ValueError(
                f"Comparison columns differ in segment {s}. "
                "This stacked version assumes the same comparison columns for all segments."
            )

    # ------------------------------------------------------------
    # Build one stacked matrix
    # ------------------------------------------------------------
    blocks = []
    row_labels = []
    seg_centers = []
    seg_boundaries = []

    current_row = 0

    for i, Segment in enumerate(plot_segments):
        data = prepared[Segment]["log2FC"]

        nrows = data.shape[0]
        if nrows == 0:
            continue

        blocks.append(data.values)
        row_labels.extend(list(data.index))

        seg_start = current_row
        seg_end = current_row + nrows - 1
        seg_centers.append((Segment, (seg_start + seg_end) / 2))
        #seg_boundaries.append(seg_end + 0.5)
        seg_boundaries.append(seg_end + 0.5 + spacer_rows / 2)

        current_row += nrows

        # spacer between segments
        if i < len(plot_segments) - 1 and spacer_rows > 0:
            spacer = np.full((spacer_rows, data.shape[1]), np.nan)
            blocks.append(spacer)
            row_labels.extend([""] * spacer_rows)
            current_row += spacer_rows

    stacked = np.vstack(blocks)

    # ------------------------------------------------------------
    # Figure sizing
    # ------------------------------------------------------------
    fig_height = max(min_fig_height, stacked.shape[0] * row_height)
    fig_width = panel_width + 1.5   # extra room for segment labels
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    # colormap with explicit color for masked / spacer cells
    cmap_obj = plt.get_cmap(cmap).copy()
    cmap_obj.set_bad(color=bad_color)

    vmax = np.log2(FCcap)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)

    im = ax.imshow(
        stacked,
        aspect='auto',
        interpolation='nearest',
        cmap=cmap_obj,
        norm=norm
    )

    # ------------------------------------------------------------
    # X axis
    # ------------------------------------------------------------
    xlabels = [x.replace("_vs_", "\nvs\n") for x in ref_comparisons]
    ax.set_xticks(range(len(xlabels)))
    ax.set_xticklabels(xlabels, fontsize=10)
    ax.set_xlabel("Comparison")

    # ------------------------------------------------------------
    # Y axis
    # ------------------------------------------------------------
    if show_feature_names:
        ax.set_yticks(range(len(row_labels)))
        ax.set_yticklabels(row_labels, fontsize=5)
    else:
        ax.set_yticks([])
        ax.tick_params(axis='y', left=False)

    # ------------------------------------------------------------
    # Segment labels + separators
    # ------------------------------------------------------------
    if show_segment_labels:
        for Segment, ycenter in seg_centers:
            ax.text(
                -0.7, ycenter,
                Segment,
                ha='right',
                va='center',
                fontsize=11,
                fontweight='bold',
                clip_on=False
            )

    # horizontal separator lines
    # for y in seg_boundaries[:-1]:
    #     ax.axhline(y, color='white', lw=1.5)
    for y in seg_boundaries[:-1]:
        ax.axhline(y, color='black', lw=1.0)

    ax.set_title("Significant pairwise fold change")

    # clean spines
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    # ------------------------------------------------------------
    # Colorbar
    # ------------------------------------------------------------
    cbar = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.03)

    ticks = np.arange(-np.log2(FCcap), np.log2(FCcap) + 1)
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([f"{2**x:.2g}×" for x in ticks])
    cbar.set_label("Fold change\n(first group / second group)")

    plt.tight_layout()
    return fig, prepared


###############################################################################
##Sparse Data Clustering

def SparseDataMerged(ChosenGenotype, Segments=Segments, Norm=False, MinJFreq=2):
        fig = plt.figure()
        plt.suptitle(ChosenGenotype)
        #plt.suptitle(ChosenMasterGroup)
        P=0
        features1 = {i:[] for i in Segments}
        features2 = {i:[] for i in Segments}
        Genotypecolors = {i:[] for i in Segments}
        JFreqcolors = {i:[] for i in Segments}
        MasterGroupcolors = {i:[] for i in Segments}
        umap_results = {i:[] for i in Segments}
        for Segment in Segments:
            if Norm:     
                CurrDF = MergedEventsDF[Segment]/pd.Series(NormFactors[Segment])
            else:
                CurrDF = MergedEventsDF[Segment]
            P+=1
            fig.add_subplot(2,4,P)        
            SelectedSamples = [s for s in CurrDF.columns 
                               #if Samples[s].MasterGroup in ChosenMasterGroup
                               if Samples[s].VirusGenotype in ChosenGenotype
                               and Samples[s].PassCovFilter[Segment] == 'PassCov'
                               and Samples[s].SegmentJFreq[Segment] >= MinJFreq]
            SelectedDFs = CurrDF[SelectedSamples]
            if Norm: 
                X_dense = SelectedDFs.to_numpy(dtype=np.float32).T
                scaler = StandardScaler(with_mean=False)
                scaled_data = scaler.fit_transform(X_dense)
                pca = PCA(n_components=10)
                pca_result = pca.fit_transform(scaled_data)
            else:
                X_sparse = SelectedDFs.sparse.to_coo().tocsr().transpose()
                scaler = StandardScaler(with_mean=False)
                scaled_data = scaler.fit_transform(X_sparse)
                pca = PCA(n_components=10)  # Reduce to 10 components
                pca_result = pca.fit_transform(scaled_data)
            umap_model = umap.UMAP(n_neighbors=15, min_dist=0.1, n_components=2, random_state=42)
            umap_results[Segment] = umap_model.fit_transform(pca_result)
            ##Find Features
            umap_df = pd.DataFrame(umap_results[Segment], columns=["UMAP1", "UMAP2"], index=SelectedDFs.columns)
            correlations = pd.DataFrame(index=SelectedDFs.index)
            correlations["UMAP1"] = SelectedDFs.T.corrwith(umap_df["UMAP1"], axis=0)
            correlations["UMAP2"] = SelectedDFs.T.corrwith(umap_df["UMAP2"], axis=0)
            top_features_umap1 = correlations["UMAP1"].abs().sort_values(ascending=False).head(25)
            top_features_umap2 = correlations["UMAP2"].abs().sort_values(ascending=False).head(25)
            bottom_features_umap1 = correlations["UMAP1"].abs().sort_values(ascending=True).head(25)
            bottom_features_umap2 = correlations["UMAP2"].abs().sort_values(ascending=True).head(25)
            features1[Segment].append(top_features_umap1)
            features2[Segment].append(top_features_umap2)
            features1[Segment].append(bottom_features_umap1)
            features2[Segment].append(bottom_features_umap2)
            ##Organise colour schema
            
            for Sample in SelectedSamples:
                MasterGroup = Samples[Sample].MasterGroup
                if MasterGroup in MasterGroup_colors:
                    MasterGroupcolors[Segment].append(MasterGroup_colors[MasterGroup])
                else:
                    MasterGroupcolors[Segment].append('#999999')
                JFreqcolors[Segment].append(Samples[Sample].SegmentJFreq[Segment])
                Genotype = Samples[Sample].VirusGenotype
                if Genotype in Genotype_colors:
                    Genotypecolors[Segment].append(Genotype_colors[Genotype])
                else:
                    Genotypecolors[Segment].append('#999999')
            plt.scatter(umap_results[Segment][:, 0], 
                        umap_results[Segment][:, 1], 
                        color=MasterGroupcolors[Segment], s=10, alpha=0.5)
            N = len(SelectedSamples)
            plt.title(Segment + ' (N = ' + str(N) + ')')
            plt.xlabel('UMAP Dimension 1')
            plt.ylabel('UMAP Dimension 2')
        return umap_results, MasterGroupcolors, Genotypecolors, JFreqcolors, features1, features2
  
def SparseDataMergedPlot(umap_results, ColorDict):
        fig = plt.figure()
        #plt.suptitle(Genotype)
        P=0
        for Segment in Segments:
            P+=1
            fig.add_subplot(2,4,P)        
            plt.scatter(umap_results[Segment][:, 0], 
                        umap_results[Segment][:, 1], 
                        color=ColorDict[Segment], s=10, alpha=0.5)
            #N = len(SelectedSamples)
            plt.title(Segment)# + ' (N = ' + str(N) + ')')
            plt.xlabel('UMAP Dimension 1')
            plt.ylabel('UMAP Dimension 2')  
    
def SparseDataMergedPlotRange(umap_results, ColorRange, Segments=Segments):
        fig = plt.figure()
        all_vals = np.concatenate([np.asarray(ColorRange[Segment]) for Segment in Segments])
        norm = mcolors.Normalize(vmin=np.percentile(all_vals, 5), vmax=np.percentile(all_vals, 95))
        #plt.suptitle(Genotype)
        P=0
        for Segment in Segments:
            P+=1
            fig.add_subplot(2,4,P)        
            plt.scatter(umap_results[Segment][:, 0], 
                        umap_results[Segment][:, 1], 
                        c=ColorRange[Segment], s=10, alpha=0.5, cmap='cividis', norm=norm)
            #N = len(SelectedSamples)
            plt.title(Segment)# + ' (N = ' + str(N) + ')')
            plt.xlabel('UMAP Dimension 1')
            plt.ylabel('UMAP Dimension 2')
            #cbar = fig.colorbar(sc, ax=fig.axes, shrink=0.8)
            #cbar.set_label('Value')
