"""Stream the sci-Plex3 UMI triplets (gene index, cell index, count; 1-based, order of the annotation files) and keep
the LINCS 978 landmark genes as a sparse cells x genes matrix. Also checks that the cell annotation order equals pData."""
import os,gzip,json,numpy as np,pandas as pd,scipy.sparse as sp,time,sys
E=os.environ["SCIPLEX3_DIR"]; D=os.environ.get("SCIPLEX3_COUNTS_DIR",E)
G=pd.read_csv(E+os.sep+r"GSM4150378_sciPlex3_A549_MCF7_K562_screen_gene.annotations.txt.gz",sep=" ")
C=pd.read_csv(E+os.sep+r"GSM4150378_sciPlex3_A549_MCF7_K562_screen_cell.annotations.txt.gz",sep="\t",header=None)
P=pd.read_csv(E+os.sep+r"GSM4150378_sciPlex3_pData.txt.gz",sep=" ",usecols=["cell"])
assert (C[0].values==P.cell.values).all(), "cell order differs"
L=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"landmark_symbols_978.json")))
hum=G.id.str.startswith("ENSG"); sym=G.gene_short_name.where(hum)
first={}
for i,s in enumerate(sym):
    if isinstance(s,str) and s not in first: first[s]=i
lm=[s for s in L if s in first]; print("landmarks found",len(lm),"of",len(L)); 
gmap=np.full(len(G)+1,-1,np.int32)
for j,s in enumerate(lm): gmap[first[s]+1]=j
rows=[];cols=[];vals=[];n=0;t=time.time()
for ch in pd.read_csv(D+os.sep+r"GSM4150378_sciPlex3_A549_MCF7_K562_screen_UMI.count.matrix.gz",sep="\t",header=None,names=["g","c","v"],dtype=np.int32,chunksize=50_000_000):
    j=gmap[ch.g.values]; k=j>=0; rows.append(ch.c.values[k]-1); cols.append(j[k]); vals.append(ch.v.values[k]); n+=len(ch)
    print(n,round(time.time()-t),flush=True)
X=sp.csr_matrix((np.concatenate(vals).astype(np.float32),(np.concatenate(rows),np.concatenate(cols))),shape=(len(C),len(lm)))
sp.save_npz(E+os.sep+r"landmark_counts_csr.npz",X); json.dump(lm,open(E+os.sep+r"landmark_symbols_found.json","w"))
print("done",X.shape,X.nnz,"triplets",n)

