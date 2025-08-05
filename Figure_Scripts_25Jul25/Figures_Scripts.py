import matplotlib.pyplot as plt
import re
from scipy import stats
import pickle
from sklearn.decomposition import TruncatedSVD, PCA
import pandas as pd
import umap
from sklearn.cluster import KMeans
import numpy as np
import matplotlib.patches as mpatches
from sklearn.preprocessing import StandardScaler
import seaborn as sns
import matplotlib as mpl
from scipy.sparse import vstack, csr_matrix

cigar_regex = re.compile(r"[^\W\d_]+|\d+")

Bases = ['A', 'C', 'G', 'T']

Segments = {'PB1': 2274,
            'PB2': 2280,
            'PA': 2151,
            'HA': 1704,
            'NP': 1497,
            'NA': 1410,
            'MP': 982,
            'NS': 838}

class MetaData(object):
    def __init__(self, Header, line):
        # Ensure the number of attributes matches the number of values
        if len(Header) != len(line):
            raise ValueError("Number of attributes and values must match.")
        for attribute, value in zip(Header, line):
            setattr(self, attribute, value)
        try:
            self.Group = Groupings[self.HOST]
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

with open('FluDVG_FinalSamplesDict_30Jul25.pkl', 'rb') as Out:
    Samples, Files, N, DVGs, SNVs, MVs, EventsDF, MicroEvents, AllVirusGenotypes, AllSegmentGenotypes, Groupings, Hosts, Sources, Types = pickle.load(Out)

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

group_to_color = {
    'Cattle': 'red',
    'Livestock': 'orange',
    'Poultry': 'yellow',
    'Feline': 'green',
    'Other Mammals': 'blue',
    'Songbirds': 'purple',
    'Waterfowl': 'cyan',
    'Predatory Birds': 'magenta',
    'Others': 'brown',
    'Pigeons': 'pink',
    'Shorebirds': 'lightblue',
    'Other Birds': 'lime',
    'Canine': 'darkgreen',
}

patches = [mpatches.Patch(color=color, label=group) for group, color in group_to_color.items()]

###############################################################################
def HistDVG():
    Groups = {'cattle': '#1f77b4',   # blue
                'chicken': '#ff7f0e',  # orange
                'turkey': '#2ca02c',   # green
                'other': '#d62728'}
    fig = plt.figure()
    P=0
    for Segment in Segments:
        P+=1
        ax1 = fig.add_subplot(2,4,P)
        for Group in Groups:
            temp = []
            for i in Samples:
                if Samples[i].HOST.lower() in Group:
                    temp.append(Samples[i].DVGs[Segment])
            ax1.hist(temp, bins=range(0,100), histtype='step', linewidth=1.5, color=Groups[Group])
        ax1.set_xlim(-5,105)
        plt.title(Segment.split("_")[-1] + " " + str(Segments[Segment] - 280) + "nts")
        N10=0
        N50=0
        N90=0
        plt.semilogy()
        ax1.set_ylim(0.1,1000)
        for i in DVGs[Segment]:
            if i > 10:
                N10 += 1
            if i > 50:
                N50 += 1
            if i > 90:
                N90 += 1
        ax1.text(0.6, 0.85, 'N = ' + str(N), transform=ax1.transAxes)
        ax1.text(0.6, 0.8, 'N10 = ' + str(N10), transform=ax1.transAxes)
        ax1.text(0.6, 0.75, 'N50 = ' + str(N50), transform=ax1.transAxes)
        ax1.text(0.6, 0.7, 'N90 = ' + str(N90), transform=ax1.transAxes)
        if P in [5,6,7,8]:
            ax1.set_xlabel("Percent Defective")
        if P in [1,5]:
            ax1.set_ylabel("Number of samples")
 
cmap = mpl.cm.cool
cmap = mpl.colors.ListedColormap(['#10efff',
'#20dfff',
'#30cfff',
'#40bfff',
'#50afff',
'#609fff',
'#708fff',
'#807fff',
'#906fff',
'#a05fff',
'#b04fff',
'#c03fff',
'#d02fff',
'#e01fff',
'#f00fff'])   
 
Group_colors = {'cattle': '#1f77b4',   # blue
                'chicken': '#ff7f0e',  # orange
                'turkey': '#2ca02c',   # green
                'other': '#d62728'}     # red
Groups = {'cattle': '#1f77b4',   # blue
          'chicken': '#ff7f0e',  # orange
          'turkey': '#2ca02c'}


Genotype_colors = {'D1.3': '#1f77b4',  # blue
                    'B3.13': '#ff7f0e',  # orange
                    'D1.1': '#2ca02c',  # green
                    'A1': '#d62728',    # red
                    'B1.1': '#9467bd',  # purple
                    'C2.1': '#8c564b',  # brown
                    'B2.1': '#e377c2',  # pink
                    'other': '#d3d3d3'} # grey  


def DVGScatterfig(Segment):
    fig = plt.figure()
    ax = fig.add_subplot(111)
    x,y,s,c = [],[],[],[]
    #NonZeroCounts = EventsDF[Segment].getnnz(axis=1)
    for Event, Counts in EventsDF[Segment].iterrows(): 
        From, To = Event.split("_")
        Hits = (Counts != 0).sum()
        #if sum(EventsDF[Segment][i]) > 10:
        x.append(int(From))
        y.append(int(To))
        s.append(max(Counts)/10)
        c.append(N-Hits)
    norm = mpl.colors.BoundaryNorm([j for j in range(1,N,2)], N)
    norm = mpl.colors.Normalize(vmin=1, vmax=N)
    im = ax.scatter(y,x,s=s,c=c, cmap=cmap, norm=norm, alpha=0.25)
    ax.set_ylim(0,Segments[Segment])
    ax.set_xlim(0,Segments[Segment])
    plt.title(Segment)
    cbar = plt.colorbar(im) 
 
def DVGScatterfigGroups(Segment):
    fig = plt.figure()
    fig.suptitle(Segment)
    Groups = {'cattle': '#1f77b4',   # blue
                'chicken': '#ff7f0e',  # orange
                'turkey': '#2ca02c'}
    ax = fig.add_subplot(111)
    for Group in Groups:

        GroupIDs = []
        x,y,s = [],[],[]
        for Sample in Samples:
            if Samples[Sample].Host.lower() in Group:
                GroupIDs.append(Sample)
        GroupDF = EventsDF[Segment][GroupIDs]
        for Event, Counts in GroupDF.iterrows(): 
            From, To = Event.split("_")

            x.append(int(From))
            y.append(int(To))
            s.append(max(Counts)/10)
        ax.scatter(y,x,s=s,c=Groups[Group], alpha=0.5)
        ax.set_ylim(0,Segments[Segment])
        ax.set_xlim(0,Segments[Segment])
        #plt.title(Group) 
    
    
def DVGScatterfigGenotype(Segment):
    fig = plt.figure()
    fig.suptitle(Segment)
    Groups = {i:0 for i in Genotype_colors}

    ax = fig.add_subplot(111)
    for Group in Groups:
        GroupIDs = []
        x,y,s = [],[],[]
        for Sample in Samples:
            if Samples[Sample].VirusGenotype in Group:
                GroupIDs.append(Sample)
        GroupDF = EventsDF[Segment][GroupIDs]
        for Event, Counts in GroupDF.iterrows(): 
            From, To = Event.split("_")
            x.append(int(From))
            y.append(int(To))
            s.append(max(Counts)/10)
        ax.scatter(y,x,s=s,c=Genotype_colors[Group], alpha=0.5)
        ax.set_ylim(0,Segments[Segment])
        ax.set_xlim(0,Segments[Segment])
        #plt.title(Group) 
 
def BarDVGness():
    GroupsN = {'cattle': 0,   # blue
                'chicken': 0,  # orange
                'turkey': 0,
                'other':0}
    for Sample in Samples:
        Group = Samples[Sample].Host.lower()
        try:
            GroupsN[Group] +=1
        except:
            GroupsN['other'] +=1
    Ns = [0,10,25,50,75,90]
    As = [0,1,2,3,4,5]
    #bar_width = 0.25
    fig = plt.figure()
    P=0
    for Segment in Segments:
        P+=1
        A=-0.3
        ax1 = fig.add_subplot(2,4,P)
        for Group in GroupsN:
            Outs = [0]*len(Ns)
            for i in Samples:
                if Samples[i].Host.lower() == Group:
                    x = Samples[i].DVGs[Segment]
                    index = max([i for i, v in enumerate(Ns) if x >= v], default=None)
                    if index is not None:
                        Outs[index] += (1/GroupsN[Group])
            Xs = [i + A for i in As]
            ax1.plot(Xs, Outs, color=Group_colors[Group])
            #ax1.bar(Xs, Outs, width=bar_width, color=Groups[Group])
            #A+=0.3
        xlabels = ['<10%','>10%','>25%','>50%','>75%','>90%']
        ax1.set_xticks(As, xlabels, rotation=45)
        for i in As[:-1]:
            ax1.axvline(x=i+0.5, color='gray', linestyle='--', alpha=0.5)
        plt.title(Segment.split("_")[-1] + " " + str(Segments[Segment] - 280) + "nts")
        #if P in [5,6,7,8]:
        ax1.set_xlabel("Ratio of DVGs to wild-type")
        if P in [1]:
            ax1.set_ylabel("Fraction of total samples per species")
    

def BarDVGnessGenotype():
    GroupsN = {i:0 for i in Genotype_colors}
    for Sample in Samples:
        Group = Samples[Sample].VirusGenotype
        try:
            GroupsN[Group] +=1
        except:
            GroupsN['other'] +=1
    print(GroupsN)
    Ns = [0,10,25,50,75,90]
    As = [0,1,2,3,4,5]
    #bar_width = 0.25
    fig = plt.figure()
    P=0
    for Segment in Segments:
        P+=1
        A=-0.3
        ax1 = fig.add_subplot(2,4,P)
        for Group in GroupsN:
            Outs = [0]*len(Ns)
            for i in Samples:
                if Samples[i].VirusGenotype == Group:
                    x = Samples[i].DVGs[Segment]
                    index = max([i for i, v in enumerate(Ns) if x >= v], default=None)
                    if index is not None:
                        Outs[index] += (1/GroupsN[Group])
            Xs = [i + A for i in As]
            ax1.plot(Xs, Outs, color=Genotype_colors[Group])
            #ax1.bar(Xs, Outs, width=bar_width, color=Groups[Group])
            #A+=0.3
        xlabels = ['<10%','>10%','>25%','>50%','>75%','>90%']
        ax1.set_xticks(As, xlabels, rotation=45)
        for i in As[:-1]:
            ax1.axvline(x=i+0.5, color='gray', linestyle='--', alpha=0.5)
        plt.title(Segment.split("_")[-1] + " " + str(Segments[Segment] - 280) + "nts")
        if P in [5,6,7,8]:
            ax1.set_xlabel("Ratio of DVGs to wild-type")
        if P in [1,5]:
            ax1.set_ylabel("Fraction of total samples per species")





def MakeScatter(Sample1, Sample2, CurrSegment, Labels):
    ##CurrSegment can be flu segment or 'All'
    x = []
    y = []
    z = []  ##Add per segment colours here
    if CurrSegment == 'All':
        for Segment in Segments:
            all_keys = set(Samples[Sample1].Events[Segment].keys()).union(set(Samples[Sample2].Events[Segment].keys()))
            x += [Samples[Sample1].Events[Segment].get(key, 0.1) for key in all_keys]
            y += [Samples[Sample2].Events[Segment].get(key, 0.1) for key in all_keys]
            #z.append(SegmentColours[Segment])
    else:
        all_keys = set(Samples[Sample1].Events[CurrSegment].keys()).union(set(Samples[Sample2].Events[CurrSegment].keys()))
        x += [Samples[Sample1].Events[CurrSegment].get(key, 0.1) for key in all_keys]
        y += [Samples[Sample2].Events[CurrSegment].get(key, 0.1) for key in all_keys]
    #print(x)
    #print(y)    
    
    #[[CS]] = cosine_similarity(np.array(x).reshape(1,-1),np.array(y).reshape(1,-1))
    #P,P0 = pearsonr(x,y)
    #P = round(P,6)
    #CS = round(CS,6)
        
    LabelRange = [0.1, 1, 10, 100, 1000, 10000, 100000, 1000000]
    locy = LabelRange[Labels]
    locx = LabelRange[Labels]
    
    fig = plt.figure()
    ax1 = fig.add_subplot(111)
    plt.semilogy()
    plt.semilogx()
    plt.xticks(LabelRange[:Labels], 
               ['0', '$10^0$', '$10^1$', '$10^2$', '$10^3$','$10^4$', '$10^5$', '$10^6$'][:Labels])
    plt.yticks(LabelRange[:Labels], 
               ['0', '$10^0$', '$10^1$', '$10^2$', '$10^3$','$10^4$', '$10^5$', '$10^6$'][:Labels])
    plt.xlim(0.01, locx*10)
    plt.ylim(0.01, locy*10)
    ax1.scatter(x,y, alpha = 0.78)
    ax1.set_title('Recombination Events Comparison', fontsize = 16)
    ax1.set_xlabel('Counts for ' + Sample1, fontsize = 16)
    ax1.set_ylabel('Counts for ' + Sample2, fontsize = 16)
    #plt.text(0.1,locy*2, "Pearson = " + str(P), fontsize = 16)
    #plt.text(0.1,locy*4, "cosine_similarity = " + str(CS), fontsize = 16)
    l = [10**i for i in range(Labels)]
    l1 = [(i/10.0 + 1) for i in l]
    l2 = [(locx) for i in l]
    l3 = (0.1,0.33,1,3.3,10,33,100,330,1000)[:Labels]
    l4 = [(i/1.1) for i in l3]
    [plt.text(locx, l4[i], "   = " + str(l[i]), fontsize = 16)for i in range(Labels)]
    ax1.scatter(l2,l3, s=l1, c = 'b')#, alpha = 0.5)
    #ax1.legend(loc="center left", shadow = True )#loc = (100000,100000))
    #ax1.get_legend().get_title().set_color("red")
    #pylab.gca().get_legend().get_texts()
    plt.show()       
                

        
def DVGPlot():#Groups):       
    AllDVGs = {}
    Groups = [i for i in Genotype_colors]
    for Group in Groups:
        AllDVGs[Group] = {j:[] for j in Segments}
        for File in Samples:
            if Group in Samples[File].VirusGenotype:
                for k in Samples[File].DVGs:
                    AllDVGs[Group][k].append(Samples[File].DVGs[k])
    fig = plt.figure()       
    P=0
    for Segment in Segments:
        P+=1
        ax1 = fig.add_subplot(2,4,P)
        Data = [AllDVGs[i][Segment] for i in Groups]
        # x = stats.mannwhitneyu(Data[0], Data[1])[1]
        # y = stats.mannwhitneyu(Data[0], Data[2])[1]
        # z = stats.mannwhitneyu(Data[1], Data[2])[1]
        # ax1.text(0.7, 0.75, 'c vs t = ' + str(round(x, 2)), transform=ax1.transAxes)
        # ax1.text(0.7, 0.7, 'c vs ch = ' + str(round(y, 2)), transform=ax1.transAxes)
        # ax1.text(0.7, 0.65, 't vs ch = ' + str(round(z, 2)), transform=ax1.transAxes)
        # x = np.random.choice(Data[0], size=100, replace=False)
        # y = np.random.choice(Data[1], size=100, replace=False)
        # z = np.random.choice(Data[2], size=100, replace=False)
        # Output = stats.friedmanchisquare(x,y,z)
        # ax1.text(0.7, 0.6, 'Friedman = ' + str(round(Output[1], 2)), transform=ax1.transAxes)
        ax1.set_xticklabels(Groups)
        ax1.boxplot(Data)
        plt.title(Segment)
        
def DVGPlotViolin():
    AllDVGs = {}
    Groups = [i for i in Genotype_colors]
    
    for Group in Groups:
        AllDVGs[Group] = {j: [] for j in Segments}
        for File in Samples:
            if Group in Samples[File].VirusGenotype:
                for k in Samples[File].DVGs:
                    AllDVGs[Group][k].append(Samples[File].DVGs[k])

    # Prepare long-form DataFrame for Seaborn
    all_data = []
    for group in Groups:
        for segment in Segments:
            values = AllDVGs[group][segment]
            for val in values:
                all_data.append({"Genotype": group, "Segment": segment, "DVG": val})

    df = pd.DataFrame(all_data)

    # Plot
    fig, axes = plt.subplots(2, 4, figsize=(16, 8), sharey=True)
    axes = axes.flatten()

    for i, segment in enumerate(Segments):
        ax = axes[i]
        sns.violinplot(
            data=df[df["Segment"] == segment],
            x="Genotype",
            y="DVG",
            palette=Genotype_colors,
            ax=ax,
            inner=None
        )
        sns.stripplot(
            data=df[df["Segment"] == segment],
            x="Genotype",
            y="DVG",
            color="k",
            size=2,
            jitter=0.2,
            ax=ax
        )
        ax.set_title(segment)
        ax.set_xlabel("")
        ax.set_ylabel("DVG Level" if i % 4 == 0 else "")
        ax.tick_params(axis='x', rotation=45)

    fig.suptitle("DVG Distribution per Segment and Genotype")
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    plt.show()
        
        
def SingleDVGPlot(Target, Segment):#Groups):       
    TargetDVGs = {}
    Groups = ['cattle', 'turkey', 'chicken', 'other']
    for Group in Groups:
        TargetDVGs[Group] = []
    for File in Samples:
        if Target in Samples[File].Events[Segment]:
            TargetDVGCount = Samples[File].Events[Segment][Target]
            FileDepth = Samples[File].ReadCounts[Segment]
            TargetDVGJFreq = (TargetDVGCount/FileDepth) * 10000
        else:
            TargetDVGJFreq = 0.0
        if Samples[File].HOST.lower() in Groups:
            TargetDVGs[Samples[File].HOST.lower()].append(TargetDVGJFreq)
        else:
            TargetDVGs['other'].append(TargetDVGJFreq)
    
    values = list(TargetDVGs.values())
    labels = list(TargetDVGs.keys())
    
    #sns.boxplot(data=plot_df, x='group', y='value', showfliers=False)
    #sns.stripplot(data=plot_df, x='group', y='value', color='black', alpha=0.5, jitter=True, size=3)
    
    fig, ax = plt.subplots(figsize=(8, 5))
    bp = ax.boxplot(values, labels=labels, patch_artist=True, showfliers=False)
    
    # Overlay points
    for i, (group, yvals) in enumerate(TargetDVGs.items(), start=1):
        xvals = np.random.normal(i, 0.05, size=len(yvals))  # jitter
        ax.plot(xvals, yvals, 'o', color='black', alpha=0.6)
        # Count non-zero values
        nonzero_count = np.count_nonzero(yvals)
        total_count = len(yvals)
        
        # Position label slightly above top value or use a fixed offset
        ymax = max(yvals) if yvals else 0
        ax.text(i, ymax + 0.05, f'n={nonzero_count}/{total_count}', ha='center', fontsize=10)
    
    # Create boxplot
    #plt.boxplot(values, labels=labels)
    plt.ylabel("DVG JFreq")
    plt.grid(True)
    plt.tight_layout()
    plt.title(Segment)
        

def MultiDVGPlot(Segment, Targets): #Targets is a tuple containing each desired target       
    TargetDVGs = {}
    Groups = ['cattle', 'turkey', 'chicken', 'other']
    for Target in Targets:
        TargetDVGs[Target] = {}
        for Group in Groups:
            TargetDVGs[Target][Group] = []
        for File in Samples:
            if Target in Samples[File].Events[Segment]:
                TargetDVGCount = Samples[File].Events[Segment][Target]
                FileDepth = Samples[File].ReadCounts[Segment]
                TargetDVGJFreq = (TargetDVGCount/FileDepth) * 10000
            else:
                TargetDVGJFreq = 0.01
            if Samples[File].HOST.lower() in Groups:
                TargetDVGs[Target][Samples[File].HOST.lower()].append(TargetDVGJFreq)
            else:
                TargetDVGs[Target]['other'].append(TargetDVGJFreq)
                
    feature_names = list(TargetDVGs.keys())
    n_features = len(TargetDVGs)
    n_groups = len(Groups)
    group_positions = np.arange(len(Groups))
    #box_width = 0.35

    group_width = 0.8
    box_width = group_width / n_groups
    offsets = np.linspace(-group_width/2 + box_width/2, group_width/2 - box_width/2, n_groups)

    fig, ax = plt.subplots(figsize=(max(8, n_features * 1.5), 6))

    group_colors = {'cattle': '#1f77b4',   # blue
                    'chicken': '#ff7f0e',  # orange
                    'turkey': '#2ca02c',   # green
                    'other': '#d62728'}     # red

    for f_idx, feature in enumerate(TargetDVGs):
        for g_idx, group in enumerate(Groups):
            yvals = TargetDVGs[feature].get(group, [])
            xpos = f_idx + offsets[g_idx]
            # Draw boxplot
            bp = ax.boxplot([yvals], positions=[xpos], widths=box_width,
                            patch_artist=True, showfliers=False)
            # Overlay individual points
            jitter = np.random.normal(loc=0, scale=0.02, size=len(yvals))
            ax.plot(xpos + jitter, yvals, 'o', color=group_colors[group], alpha=0.6, markersize=3)
            # Annotate with nonzero / total
            nonzero = np.count_nonzero(np.array(yvals) > 0.01)
            total = len(yvals)
            ymax = max(yvals) if yvals else 0
            #if nonzero > 10:
                #ax.text(xpos, 400, f'N={nonzero}', ha='center', fontsize=8)

    # Axes settings
    x_labels = []
    x_positions = []
    for f_idx, feature_name in enumerate(feature_names):
        for g_idx, group in enumerate(Groups):
            xpos = f_idx + offsets[g_idx]
            x_positions.append(xpos)
            x_labels.append(group)
            # Add feature label above group boxes
            if g_idx == 0:
                ax.text(f_idx, ax.get_ylim()[1] + 0.1, feature_name, ha='center', va='bottom', fontsize=10, fontweight='bold')
    
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, rotation=45, ha='right')
    
    # Final plot settings
    ax.set_xlabel('DVG Coordinates')
    ax.set_ylabel('DVG JFreq')
    features_per_block = 3
    for i in range(features_per_block, len(feature_names), features_per_block):
        ax.axvline(x=i - 0.5, color='gray', linestyle='--', alpha=0.5)
        
    for i in range(1, len(feature_names), 1):
        ax.axvline(x=i - 0.5, color='gray', linestyle='--', alpha=0.1)
    plt.tight_layout()
    plt.semilogy()
    plt.show()



def MultiSparseData():
        colors = []
        for Sample in Samples:
            Group = Samples[Sample].Host.lower()
            if Group in Group_colors:
                colors.append(Group_colors[Group])
            else:
                colors.append('#d62728')
        fig = plt.figure()
        P=0
        for Segment in Segments:
            P+=1
            fig.add_subplot(2,4,P)

            X_sparse = EventsDF[Segment].sparse.to_coo().tocsr().transpose()
            scaler = StandardScaler(with_mean=False)
            scaled_data = scaler.fit_transform(X_sparse)
            pca = PCA(n_components=10)  # Reduce to 10 components
            pca_result = pca.fit_transform(scaled_data)
            umap_model = umap.UMAP(n_neighbors=15, min_dist=0.1, n_components=2, random_state=42)
            umap_result = umap_model.fit_transform(pca_result)
            plt.scatter(umap_result[:, 0], umap_result[:, 1], color=colors, s=10)
            plt.title(Segment)
            plt.xlabel('UMAP Dimension 1')
            plt.ylabel('UMAP Dimension 2')


#########PCA/UMAP per segment
def SparseData(Segment):
        fig = plt.figure()
        fig.add_subplot(111)

        X_sparse = EventsDF[Segment].sparse.to_coo().tocsr().transpose()
        scaler = StandardScaler(with_mean=False)
        scaled_data = scaler.fit_transform(X_sparse)
        pca = PCA(n_components=10)  # Reduce to 10 components
        pca_result = pca.fit_transform(scaled_data)
        umap_model = umap.UMAP(n_neighbors=15, min_dist=0.1, n_components=2, random_state=42)
        umap_result = umap_model.fit_transform(pca_result)

        colors = []
        for Sample in Samples:
            Group = Samples[Sample].VirusGenotype
            if Group in Genotype_colors:
                colors.append(Genotype_colors[Group])
            else:
                colors.append('k')
        # for Sample in Samples:
        #     Group = Samples[Sample].Host.lower()
        #     if Group in Group_colors:
        #         colors.append(Group_colors[Group])
        #     else:
        #         colors.append('#d62728')

        plt.scatter(umap_result[:, 0], umap_result[:, 1], color=colors, s=10)
        plt.title(Segment)
        plt.xlabel('UMAP Dimension 1')
        plt.ylabel('UMAP Dimension 2')
        
        # umap_df = pd.DataFrame(umap_result, columns=["UMAP1", "UMAP2"], index=EventsDF[Segment].columns)
        # correlations = pd.DataFrame(index=EventsDF[Segment].index)
        # correlations["UMAP1"] = EventsDF[Segment].T.corrwith(umap_df["UMAP1"], axis=0)
        # correlations["UMAP2"] = EventsDF[Segment].T.corrwith(umap_df["UMAP2"], axis=0)
        
        # top_features_umap1 = correlations["UMAP1"].abs().sort_values(ascending=False).head(5)
        # top_features_umap2 = correlations["UMAP2"].abs().sort_values(ascending=False).head(5)
        
        # print(Segment)
        # print("Top features driving UMAP1 separation:")
        # print(top_features_umap1)
        
        # print("\nTop features driving UMAP2 separation:")
        # print(top_features_umap2)
        
        # top_features = pd.Index(top_features_umap1.index.tolist() + top_features_umap2.index.tolist()).unique()

        # for feature in top_features:
        #     expression = EventsDF[Segment].loc[feature]
        #     expression = np.log1p(expression)  # optional: log transform
        
        #     # Align expression to UMAP index
        #     umap_df["expression"] = expression.reindex(umap_df.index)
        
        #     plt.figure(figsize=(6, 5))
        #     plt.scatter(
        #         umap_df["UMAP1"],
        #         umap_df["UMAP2"],
        #         c=umap_df["expression"],
        #         cmap="plasma",
        #         s=10,
        #         edgecolors='none'
        #     )
        #     plt.colorbar(label=f"log(1 + expression)")
        #     plt.title(f"{Segment} – Feature: {feature}")
        #     plt.xlabel("UMAP1")
        #     plt.ylabel("UMAP2")
        #     plt.tight_layout()
        #     plt.show()
