"""Collects the sci-Plex3 summaries into table S53."""
import os, pandas as pd
E=os.environ["SCIPLEX3_DIR"]
rows=[]
for lam in ["0.1","0.5","0.9"]:
    d=pd.read_csv(E+os.sep+rf"sciplex3_summary_lam{lam}.csv")
    for _,r in d.iterrows():
        alg,comp=r.signature.split("_"); 
        if alg=="z" and lam!="0.5": continue
        rows.append(dict(subset=r.subset,algorithm={"z":"standardized difference","CD":"characteristic direction"}[alg],comparison={"vehicle":"vehicle cells","batch":"all cells of cell line and replicate"}[comp],cd_shrinkage=lam if alg=="CD" else "",quantity=r.quantity,estimate=r.estimate,lo95=r.lo95,hi95=r.hi95,records=r.records,drugs=r.drugs))
d=pd.read_csv(E+os.sep+r"sciplex3_summary_plate.csv")
for _,r in d.iterrows():
    rows.append(dict(subset=r.subset,algorithm="robust z-score of well profiles",comparison={"z_plate_population":"all wells of the plate","z_plate_vehicle":"vehicle wells of the plate"}[r.signature],cd_shrinkage="",quantity=r.quantity,estimate=r.estimate,lo95=r.lo95,hi95=r.hi95,records=r.records,drugs=r.drugs))
T=pd.DataFrame(rows); T.to_csv(os.path.join(E,"S53_sciplex3_construction_test.csv"),index=False,lineterminator="\r\n")
L=T[T.quantity=="lead_SHARED_minus_TRANSFER"]; print(L[L.subset=="all doses"][["algorithm","comparison","cd_shrinkage","estimate","lo95","hi95"]].to_string(index=False)); print(len(T))
