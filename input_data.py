import csv, math, sys, hashlib
from pathlib import Path
VOLS=[('Caudate nucleus','NC_T'),('Globus pallidus','GP_T'),('Putamen','P_T'),('Subthalamic nucleus','NS_T'),('Substantia nigra','SN_T'),('Brainstem','BS'),('SMA','SMA_T'),('Lateral ventricle','LV_T'),('Inferior lateral ventricle','ILV_T'),('Third ventricle','3V_T'),('Fourth ventricle','4V_T'),('Total GM','TOTALGM'),('Cortical GM','CORTICALGM'),('Subcortical GM','SUBCORTICALGM'),('Cerebellar GM','CEREBELLARGM'),('Total WM','TOTALWM_DERIVED'),('Cerebrum WM','CEREBRUMWM_T'),('Cerebellum WM','CEREBELLUMWM_T'),('Brain','BRAIN')]
ASYMS=[('Caudate nucleus','AsymetryNC'),('Globus pallidus','AsymetryGP'),('Putamen','AsymetryP'),('Subthalamic nucleus','AsymetryNS'),('Substantia nigra','AsymetrySN'),('SMA','Asymetry_SMA'),('Lateral ventricle','Asymetry_LV'),('Inferior lateral ventricle','AsymetryILV'),('Cerebrum GM','AsymetryCEREBRUMGM'),('Cerebellum GM','AsymetryCEREBELLUMGM'),('Cerebrum WM','AsymetyCEREBRUMWM'),('Cerebellum WM','AsymetryCEREBELLUMWM'),('LI','LI')]

fields=sorted({'GROUP','SEX','AGE','ICV','FOG DEGREE','CEREBRUMGM_L','CEREBRUMGM_R','CEREBRUMWM_L','CEREBRUMWM_R'} | {k for _,k in VOLS+ASYMS if k not in ('LI','TOTALWM_DERIVED')})
if not __debug__: raise RuntimeError("Run with assertions enabled.")

def load():
    src=Path(sys.argv[1])
    rows=[]
    seen=set()
    with src.open(encoding='utf-8-sig',newline='') as f:
        for n,row in enumerate(csv.DictReader(f),2):
            r={k:float(row[k]) for k in fields if k!='FOG DEGREE'}
            assert r['GROUP'] in [1,2,3] and r['SEX'] in [1,2] and r['ICV']>0
            if r['GROUP']==1:
                r['FOG DEGREE']=float(row['FOG DEGREE'])
                assert 0<=r['FOG DEGREE']<=36
            assert all(math.isfinite(x) for x in r.values())
            profile=tuple(r[k] for k in fields if k not in ('GROUP','SEX','AGE','ICV','FOG DEGREE'))
            if profile in seen:raise ValueError('Repeated imaging profile. Verify independent records before analysis. CSV row '+str(n))
            seen.add(profile)
            l=r['CEREBRUMGM_L']+r['CEREBRUMWM_L']
            h=r['CEREBRUMGM_R']+r['CEREBRUMWM_R']
            r['TOTALWM_DERIVED']=r['BRAIN']-r['TOTALGM']
            r['LI']=r['LI_CALCULATED']=(l-h)/(l+h)
            r['excel_row']=n
            rows.append(r)
    assert [sum(r['GROUP']==g for r in rows) for g in [1,2,3]]==[39]*3, 'Check cohort size. Do not pad input.'
    return rows,hashlib.sha256(src.read_bytes()).hexdigest()
