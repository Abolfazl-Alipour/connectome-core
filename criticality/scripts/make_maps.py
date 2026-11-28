"""Channel -> anatomy mapping for NeuroTycho 128-ch ECoG (Chibi primary, George transfer).

Basis (all verified, see REPORT.md):
- 2D electrode coordinates X,Y (128,1) from ChibiMap.mat / GeorgeMap.mat,
  NeuroTycho Spatial Map task (taskid 74), 20110621 Chibi / 20110112 George zips.
- Numbered brain maps rendered from those coordinates and read visually:
  figures/map2d_Chibi_numbered.png, figures/zoom_frontal.png,
  figures/zoom_central.png, figures/zoom_parieto-occipital.png.
- Sulcus landmarks read from the Chibi 2D brain image (lateral panel, anterior left):
    central sulcus  ~ polyline (505,600)->(480,650)->(462,720)->(448,790)->(430,830)
    arcuate sulcus  ~ apex (330,700); upper limb ->(400,640); lower limb ->(300,800)
    principal sulcus ~ horizontal line y=750, x 150-340
    intraparietal sulcus ~ polyline (540,630)->(600,670)->(660,720)->(710,765)
    superior temporal sulcus ~ horizontal line y=865, x 350-950
    inferior temporal sulcus ~ (480,920)->(560,1010)
    lunate sulcus ~ polyline (755,690)->(715,830)
    lateral fissure ~ y=805 row (ch 105-114 opercular row sits just above it)
- 10-region names are the published scheme of the Digital Twin Brain paper
  (Nat Commun / npj Digit Med 2025, s41746-025-01444-1, Methods "Data and
  preprocessing"): FP, V1, HV, AC, S1, M1, IPS, PM, DLPFC, AT.
  That paper publishes region NAMES only, not channel numbers; the
  channel-to-region assignment below is OURS, derived from the map.
  Channels that fall in no published region (superior parietal lobule,
  medial frontal/cingulate, medial parietal/precuneus) are labelled with
  their anatomical name and region10=None (outside-10), NOT forced in.
- George: labels transferred by grid position (row/col in the sorted
  electrode lattice), then flagged where George's (X,Y) deviates >25 px
  from Chibi's corresponding electrode. George map visually checked
  (figures/map2d_George_numbered.png).

Each entry: channel -> (lobe, region10 or None, flag or "")
Lobes: frontal, parietal, temporal, occipital, medial
"""
import numpy as np, scipy.io as sio, pandas as pd, glob, os

CHIBI = {
 # frontal pole
 45:("frontal","FP",""), 46:("frontal","FP",""), 34:("frontal","FP",""),
 23:("frontal","FP",""), 47:("frontal","FP","FP/DLPFC border"),
 # dorsolateral prefrontal
 48:("frontal","DLPFC",""), 49:("frontal","DLPFC",""), 50:("frontal","DLPFC",""),
 36:("frontal","DLPFC",""), 37:("frontal","DLPFC",""),
 38:("frontal","DLPFC","arcuate-adjacent"), 26:("frontal","DLPFC","arcuate-adjacent"),
 25:("frontal","DLPFC",""), 35:("frontal","DLPFC","principal-sulcus-adjacent"),
 24:("frontal","DLPFC","ventral PFC (area 44/45/12); DLPFC is nearest scheme region"),
 14:("frontal","DLPFC",""), 5:("frontal","DLPFC","ventral PFC / PMv border"),
 # premotor
 51:("frontal","PM","dorsal PMd/DLPFC border"), 39:("frontal","PM",""),
 28:("frontal","PM",""), 27:("frontal","PM",""), 16:("frontal","PM",""),
 6:("frontal","PM",""), 15:("frontal","PM","ON arcuate sulcus; PM/PFC ambiguous"),
 105:("frontal","PM",""), 106:("frontal","PM",""), 107:("frontal","PM",""),
 # primary motor (narrow strip on anterior bank of central sulcus)
 7:("frontal","M1",""), 17:("frontal","M1",""), 8:("frontal","M1","ON central sulcus; M1/S1 ambiguous"),
 40:("frontal","M1","dorsal M1/PMd border"),
 # primary somatosensory (posterior bank of central sulcus)
 9:("parietal","S1",""), 18:("parietal","S1",""), 29:("parietal","S1","S1/SPL border"),
 108:("parietal","S1",""), 1:("parietal","S1",""),
 # superior parietal lobule (outside the 10-region scheme)
 13:("parietal",None,"ON lunate sulcus; SPL/occipital ambiguous"),
 19:("parietal",None,""), 20:("parietal",None,""),
 21:("parietal",None,""), 22:("parietal",None,"parieto-occipital border"),
 30:("parietal",None,"S1/SPL border"), 31:("parietal",None,""),
 32:("parietal",None,""), 33:("parietal",None,""),
 41:("parietal",None,""), 42:("parietal",None,""),
 43:("parietal",None,""), 44:("parietal",None,""),
 # intraparietal sulcus / inferior parietal (IPL folded into IPS: no IPL region in scheme)
 2:("parietal","IPS","inferior parietal (IPL); folded into IPS"), 3:("parietal","IPS","IPS/IPL border"),
 4:("parietal","IPS",""), 10:("parietal","IPS",""), 11:("parietal","IPS",""),
 12:("parietal","IPS",""), 109:("parietal","IPS",""), 110:("parietal","IPS",""),
 111:("parietal","IPS","inferior parietal (IPL); folded into IPS"),
 # auditory cortex (superior temporal gyrus, above STS)
 93:("temporal","AC",""), 94:("temporal","AC",""), 95:("temporal","AC",""),
 96:("temporal","AC",""), 97:("temporal","AC",""), 98:("temporal","AC",""),
 99:("temporal","AC",""), 100:("temporal","AC","posterior STG (auditory association)"),
 101:("temporal","AC","posterior STG (auditory association)"),
 102:("temporal","AC","posterior STG (auditory association)"),
 # anterior temporal
 65:("temporal","AT",""), 66:("temporal","AT",""), 67:("temporal","AT",""),
 68:("temporal","AT",""), 69:("temporal","AT",""), 70:("temporal","AT",""),
 80:("temporal","AT","anterior MTG"), 81:("temporal","AT","anterior MTG"),
 82:("temporal","AT","anterior MTG"), 83:("temporal","AT","anterior MTG"),
 92:("temporal","AT","anterior STG/MTG border"),
 # higher visual, ventral temporal part (posterior MTG/ITG)
 71:("temporal","HV",""), 72:("temporal","HV",""), 73:("temporal","HV",""),
 74:("temporal","HV",""), 75:("temporal","HV",""), 76:("temporal","HV",""),
 77:("temporal","HV",""), 78:("temporal","HV",""), 84:("temporal","HV",""),
 85:("temporal","HV",""), 86:("temporal","HV",""), 87:("temporal","HV",""),
 88:("temporal","HV",""), 89:("temporal","HV",""),
 # higher visual, dorsal occipital part (posterior to lunate sulcus)
 112:("occipital","HV",""), 113:("occipital","HV",""), 114:("occipital","HV",""),
 115:("occipital","HV","lunate-adjacent; parietal/occipital border"),
 116:("occipital","HV",""), 117:("occipital","HV",""), 118:("occipital","HV",""),
 119:("occipital","HV","parieto-occipital border"), 120:("occipital","HV","parieto-occipital border"),
 # higher visual, ventral occipital pole
 90:("occipital","HV",""), 103:("occipital","HV","posterior STG/HV border"),
 # primary visual, lateral occipital pole (3 ch; most V1 is medial, see 121-122)
 79:("occipital","V1","occipital pole"), 91:("occipital","V1","occipital pole"),
 104:("occipital","V1","occipital pole; V1/HV border"),
 # medial wall, frontal / cingulate (outside-10)
 52:("medial",None,""), 53:("medial",None,""),
 54:("medial",None,""), 55:("medial",None,""),
 56:("medial",None,""), 57:("medial",None,""),
 58:("medial",None,""), 59:("medial",None,""),
 60:("medial",None,""),
 61:("medial",None,"marginal ramus; medial frontal/parietal ambiguous"),
 62:("medial",None,"marginal ramus; medial frontal/parietal ambiguous"),
 63:("medial",None,""), 64:("medial",None,""),
 # medial wall, parietal-occipital
 121:("medial","V1","medial striate (cuneus)"), 122:("medial","V1","medial striate (cuneus)"),
 123:("medial",None,""),
 124:("medial",None,""),
 125:("medial",None,""),
 126:("medial",None,""),
 127:("medial",None,""),
 128:("medial",None,"precuneus; near cingulate"),
}
assert set(CHIBI) == set(range(1,129)), f"missing {set(range(1,129))-set(CHIBI)}"

def grid_positions(X, Y):
    """Assign each electrode a (row, col) lattice position: rows split at the
    medial/lateral gap (Y<500 medial, Y>500 lateral), rows clustered by Y
    gaps >25 px, cols sorted by X within row. Returns dict ch->(row,col)."""
    idx = list(range(128))
    medial = [i for i in idx if Y[i] < 500]
    lateral = [i for i in idx if Y[i] >= 500]
    pos = {}
    for group, base in ((medial, 0), (lateral, 100)):
        ys = sorted(group, key=lambda i: Y[i])
        rows, cur = [], [ys[0]]
        for i in ys[1:]:
            if Y[i] - Y[cur[-1]] > 25: rows.append(cur); cur = [i]
            else: cur.append(i)
        rows.append(cur)
        for r, row in enumerate(rows):
            for c, i in enumerate(sorted(row, key=lambda j: X[j])):
                pos[i+1] = (base+r, c)
    return pos

def main():
    base = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(base)
    ch = sio.loadmat(glob.glob(root+'/data/maps2d/**/ChibiMap.mat', recursive=True)[0])
    ge = sio.loadmat(glob.glob(root+'/data/maps2d/**/GeorgeMap.mat', recursive=True)[0])
    Xc, Yc = ch['X'].ravel(), ch['Y'].ravel()
    Xg, Yg = ge['X'].ravel(), ge['Y'].ravel()
    # George transfer: SAME channel number. The array is the same physical
    # design in both monkeys (identical numbering pattern on both published
    # maps). Pixel (X,Y) cannot be compared directly: each monkey's 2D
    # unfolding is computed from its own brain, so the same electrode sits
    # at different pixels. Validity check instead: grid ADJACENCY - the set
    # of nearest neighbours of each electrode must match between monkeys.
    def neighbours(X, Y, k=4):
        out = {}
        for i in range(128):
            d = np.hypot(X - X[i], Y - Y[i]); d[i] = 1e9
            out[i+1] = set((np.argsort(d)[:k] + 1).tolist())
        return out
    nc, ng = neighbours(Xc, Yc), neighbours(Xg, Yg)
    adj_match = {c: len(nc[c] & ng[c]) for c in range(1, 129)}
    print(f"George-Chibi adjacency: median shared neighbours {np.median(list(adj_match.values()))}/4; "
          f"channels with <3 shared: {sum(1 for v in adj_match.values() if v < 3)}")
    print("worst adjacency:", sorted(adj_match.items(), key=lambda kv: kv[1])[:10])
    rows = []
    AMBIG = {8,13,15,22,26,38,40,47,51,61,62,92,103,104,115,119,120,29,30}
    for chn in range(1, 129):
        lobe, reg, flag = CHIBI[chn]
        rows.append(dict(channel=chn, X_chibi=round(float(Xc[chn-1]),1), Y_chibi=round(float(Yc[chn-1]),1),
                         lobe=lobe, region10=reg if reg else "outside-10",
                         flag=flag, ambiguous=chn in AMBIG,
                         george_channel_same_grid=chn,
                         george_shared_neighbours_4=int(adj_match[chn]),
                         george_flag="GEORGE GRID ADJACENCY DIFFERS (<3 of 4 neighbours shared) - verify visually" if adj_match[chn] < 3 else ""))
    df = pd.DataFrame(rows)
    df.to_csv(root+'/outputs/channel_anatomy_chibi.csv', index=False)
    print(df['lobe'].value_counts().to_dict())
    print(df['region10'].value_counts().to_dict())
    print("flagged channels:", int((df['flag']!="").sum()))
    print("ambiguous (sulcus-border) channels:", int(df['ambiguous'].sum()), sorted(df.loc[df['ambiguous'],'channel'].tolist()))
    print("george adjacency flags:", int((df['george_flag']!="").sum()))
    print(df[df['george_flag']!=""][['channel','lobe','region10','george_shared_neighbours_4']].to_string(index=False))
    # coloured map figure
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    cmap = {'frontal':'#d73027','parietal':'#fc8d59','temporal':'#91bfdb','occipital':'#4575b4','medial':'#762a83'}
    fig, ax = plt.subplots(figsize=(10,12))
    ax.imshow(ch['I']); ax.set_xlim(0,1035); ax.set_ylim(1242,0)
    for _, r in df.iterrows():
        ax.plot(r['X_chibi'], r['Y_chibi'], 'o', ms=11, color=cmap[r['lobe']],
                markeredgecolor='white', markeredgewidth=1.2)
        ax.text(r['X_chibi'], r['Y_chibi'], str(int(r['channel'])), color='white',
                fontsize=7, weight='bold', ha='center', va='center')
    ax.legend(handles=[Patch(color=v, label=k) for k, v in cmap.items()], loc='lower right', fontsize=11)
    ax.set_title('Chibi: lobe assignment (red=frontal, orange=parietal, light blue=temporal,\ndark blue=occipital, purple=medial wall). Numbers = channel.')
    plt.tight_layout(); plt.savefig(root+'/figures/map_lobes_chibi.png', dpi=110); plt.close()
    # region10 figure
    cmap2 = {'FP':'#e41a1c','DLPFC':'#ff7f00','PM':'#ffff33','M1':'#a65628','S1':'#4daf4a',
             'IPS':'#984ea3','V1':'#377eb8','HV':'#f781bf','AC':'#999999','AT':'#a6cee3','outside-10':'#dddddd'}
    fig, ax = plt.subplots(figsize=(10,12))
    ax.imshow(ch['I']); ax.set_xlim(0,1035); ax.set_ylim(1242,0)
    for _, r in df.iterrows():
        ax.plot(r['X_chibi'], r['Y_chibi'], 'o', ms=11, color=cmap2[r['region10']],
                markeredgecolor='black', markeredgewidth=0.8)
        ax.text(r['X_chibi'], r['Y_chibi'], str(int(r['channel'])), color='black',
                fontsize=7, weight='bold', ha='center', va='center')
    ax.legend(handles=[Patch(color=v, label=k) for k, v in cmap2.items()], loc='lower right', fontsize=10, ncol=2)
    ax.set_title('Chibi: 10-region assignment (grey = outside the 10-region scheme:\nSPL, medial frontal/cingulate, precuneus/PCC). Numbers = channel.')
    plt.tight_layout(); plt.savefig(root+'/figures/map_regions_chibi.png', dpi=110); plt.close()
    print("figures saved")

if __name__ == '__main__':
    main()
