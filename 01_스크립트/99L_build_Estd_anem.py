#!/usr/bin/env python3
# Part of the public analysis code for anaemia flags from national health screening in Korean districts, 2011-2024 (MIT licence). Inputs are read from environment variables; see README.md.
from pathlib import Path
import hashlib, json, os, re, sqlite3
import pandas as pd
import numpy as np
import unicodedata
ROOT=Path(__file__).resolve().parents[3]
RAW=Path(os.environ['ST_KOSIS_RAW'])
OUT=Path(__file__).resolve().parents[1]/'02_패널'
OUT.mkdir(exist_ok=True)
DB=Path(os.environ['ST_REF_DATASET'])
SD=dict(zip(['서울','부산','대구','인천','광주','대전','울산','경기','강원','충북','충남','전북','전남','경북','경남','제주','세종'],['서울시','부산시','대구시','인천시','광주시','대전시','울산시','경기도','강원도','충청북도','충청남도','전라북도','전라남도','경상북도','경상남도','제주도','세종시']))
CITIES=['고양시','성남시','수원시','안산시','안양시','용인시','부천시','청주시','천안시','전주시','포항시','창원시','화성시']
def key_for(sd,sg):
    sg=re.sub(r'\s+','',sg)
    sg=re.sub(r'\([^)]*\)','',sg)
    sg={'여주군':'여주시','당진군':'당진시','통합청주시':'청주시','통합창원시':'창원시'}.get(sg,sg)
    if sd=='인천시' and sg=='남구': sg='미추홀구'
    if sg=='군위군': sd='대구시'
    if sg in ('세종','세종특별자치시','연기군'): sd,sg='세종시','세종시'
    role='primary'
    if sg=='청원군': sg,role='청주시','merged'
    for city in CITIES:
        if sg.startswith(city) and sg!=city and sg.endswith('구'): sg,role=city,'sub';break
    return sd+'|'+sg,role

def read_region(name,cat):
    d=pd.read_csv(RAW/name,dtype=str)
    d=d[d.C3.eq(cat)].copy()
    assert not d.duplicated(['PRD_DE','C1','C2_NM']).any(),name
    d['value']=pd.to_numeric(d.DT,errors='coerce')
    traces=[]; nationals={}
    for (yr,sex),g in d.groupby(['PRD_DE','C2_NM']):
        headers={r.C1:r.C1_NM for r in g.itertuples() if r.C1_NM in SD}
        nat=g[g.C1_NM.eq('계')]
        assert len(nat)==1,(name,yr,sex,'national')
        nationals[(int(yr),sex)]=float(nat.value.iloc[0])
        for r in g.itertuples():
            if r.C1_NM=='계':continue
            if r.C1 in headers:
                if any(c!=r.C1 and c.startswith(r.C1) for c in g.C1):continue
                sd=SD[r.C1_NM]
                sg='세종시' if sd=='세종시' else r.C1_NM
            else:
                parents=[c for c in headers if r.C1.startswith(c)]
                assert len(parents)==1,(name,yr,r.C1,r.C1_NM,parents)
                sd=SD[headers[parents[0]]];sg=r.C1_NM
            key,role=key_for(sd,sg)
            traces.append(dict(year=int(yr),sex=sex,key=key,role=role,raw_code=r.C1,raw_name=r.C1_NM,value=r.value))
    t=pd.DataFrame(traces)
    rows=[]
    for (yr,sex,key),g in t.groupby(['year','sex','key']):
        if g.role.eq('primary').any():g=g[~g.role.eq('sub')]
        if len(g)>1 and g.role.eq('primary').all() and g.value.notna().sum()==1:
            names=set(g.raw_name)
            if names <= {'당진군','당진시'} or names <= {'연기군','세종'}:
                g=g[g.value.notna()]
        rows.append(dict(year=yr,sex=sex,key=key,value=g.value.sum(min_count=len(g))))
    z=pd.DataFrame(rows)
    checks=[]
    for (yr,sex),g in z.groupby(['year','sex']):
        total=g.value.sum(min_count=len(g));nat=nationals[(yr,sex)]
        checks.append(dict(table=name,year=yr,sex=sex,district_sum=float(total),national=nat,difference=float(total-nat),missing=int(g.value.isna().sum())))
    return z,t,checks

def main():
    num,nt,nc=read_region('DT_35007_N103.csv','00307')
    den,dt,dc=read_region('DT_35007_N098.csv','001')
    p=num.merge(den,on=['year','sex','key'],suffixes=('_cases','_examinees'),validate='one_to_one',how='outer')
    p=p.rename(columns={'value_cases':'cases','value_examinees':'examinees'})
    con=sqlite3.connect(f'file:{DB}?mode=ro',uri=True)
    keys=set(pd.read_sql_query('SELECT DISTINCT key FROM region_year',con).key);con.close()
    unknown=sorted(set(p.key)-keys)
    checks=pd.DataFrame(nc+dc)
    errors=[]
    if unknown:errors.append({'unmapped_keys':unknown})
    if checks['difference'].ne(0).any():errors.append({'national_mismatch':checks[checks['difference'].ne(0)].to_dict('records')})
    if p[['cases','examinees']].isna().any().any():errors.append('missing_counts')
    if ((p.cases<0)|(p.examinees<=0)|(p.cases>p.examinees)).any():errors.append('invalid_counts')
    wide=p.pivot(index=['year','key'],columns='sex',values=['cases','examinees'])
    for v in ['cases','examinees']:
        if (wide[v]['남자']+wide[v]['여자']-wide[v]['합계']).ne(0).any():errors.append(v+'_sex_sum')
    hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in RAW.glob('*.csv')}
    audit={'cred':{'raw_counts_validated':not errors,'E_ready':False,'model_ready':False},'errors':errors,'source_sha256':hashes,'rows':len(p),'years':sorted(p.year.unique().tolist()),'annual_districts':p[p.sex.eq('합계')].groupby('year').size().to_dict(),'national_checks':checks.to_dict('records')}
    (OUT/'numbers_anem_source.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n')
    nt.to_csv(OUT/'anem_numerator_trace.csv',index=False)
    dt.to_csv(OUT/'anem_denominator_trace.csv',index=False)
    p.to_csv(OUT/'anem_raw_region_sex.csv',index=False)
    print(json.dumps({k:audit[k] for k in ['cred','errors','rows','annual_districts']},ensure_ascii=False))
    assert not errors,'N1 source gate failed; see numbers_anem_source.json'


def build_expected():
    audit=json.loads((OUT/'numbers_anem_source.json').read_text())
    assert audit['cred']['raw_counts_validated']
    p=pd.read_csv(OUT/'anem_raw_region_sex.csv')
    bands=['0-19']+[f'{a}-{a+4}' for a in range(20,85,5)]+['85+']
    def band(a):
        a=re.sub(r'\s+','',a)
        if a=='19세이하':return '0-19'
        if a=='85세이상':return '85+'
        if '~' in a:return a.replace('세','').replace('~','-')
        return None
    mats=[]; national_zero_residual=[]
    for file,grp,col in [('DT_35007_N099_national_long.csv','계','examinees'),('DT_35007_N104_national_long.csv','빈혈증','cases')]:
        d=pd.read_csv(RAW/file);d=d[d.grp.eq(grp)&d.sex.isin(['남자','여자'])].copy()
        d['band']=d.age.map(band)
        m=d[d.band.notna()].pivot(index=['year','sex'],columns='band',values='value').reindex(columns=bands)
        totals=d[d.age.eq('계')].set_index(['year','sex']).value
        for ix in m.index[m.isna().any(axis=1)]:
            assert totals.loc[ix]==m.loc[ix].sum(),(file,ix,'national residual nonzero')
            national_zero_residual.append([file,int(ix[0]),ix[1],m.loc[ix][m.loc[ix].isna()].index.tolist()])
            m.loc[ix]=m.loc[ix].fillna(0)
        assert m.notna().all().all() and (m>=0).all().all()
        assert np.allclose(m.sum(axis=1),totals.reindex(m.index))
        actual=p.groupby(['year','sex'])[col].sum().reindex(m.index)
        assert np.allclose(actual,totals.reindex(m.index)),file
        mats.append(m)
    ex,ca=mats
    assert (ex>0).all().all() and (ca<=ex).all().all()
    hdr={'서울특별시':'서울시','부산광역시':'부산시','대구광역시':'대구시','인천광역시':'인천시','광주광역시':'광주시','대전광역시':'대전시','울산광역시':'울산시','세종특별자치시':'세종시','경기도':'경기도','강원도':'강원도','강원특별자치도':'강원도','충청북도':'충청북도','충청남도':'충청남도','전라북도':'전라북도','전북특별자치도':'전라북도','전라남도':'전라남도','경상북도':'경상북도','경상남도':'경상남도','제주특별자치도':'제주도','제주도':'제주도'}
    rows=[];hashes={};zero_residual=[];inactive_population=[]
    for yr in sorted(p.year.unique()):
        fp=Path(os.environ['ST_FBDZIP'], f'{yr}.csv')
        hashes[str(fp)]=hashlib.sha256(fp.read_bytes()).hexdigest()
        d=pd.read_csv(fp,encoding='cp949',dtype=str)
        for col in ['행정구역별','연령별']:d[col]=d[col].map(lambda x:unicodedata.normalize('NFC',x).strip())
        for sex in ['남자','여자']:d[sex]=pd.to_numeric(d[sex].str.replace(',',''),errors='coerce')
        blocks=d['행정구역별'].ne(d['행정구역별'].shift()).cumsum()
        sd=None;city=None
        for _,g in d.groupby(blocks,sort=False):
            nm=g['행정구역별'].iloc[0]
            if nm=='전국':continue
            if nm in hdr:
                sd=hdr[nm];city=None
                if sd!='세종시':continue
                g=g.drop_duplicates('연령별')
            if g[['남자','여자']].isna().all().all():
                inactive_population.append([int(yr),nm]);continue
            sg=nm.split('-')[-1]
            if sg.endswith('시'):city=sg
            elif sg.endswith('구') and city and sd not in ['서울시','부산시','대구시','인천시','광주시','대전시','울산시']:continue
            else:city=None
            assert sd is not None,nm
            key,role=key_for(sd,sg)
            for sex in ['남자','여자']:
                a=g.set_index('연령별')[sex]
                ages=[f'{i}-{i+4}세' for i in range(0,100,5)]+['100세 이상']
                vals=a.reindex(ages)
                total=a.get('계',np.nan)
                assert pd.notna(total),(yr,nm,sex,'total')
                if vals.isna().any():
                    assert all(v in ['95-99세','100세 이상'] for v in vals[vals.isna()].index),(yr,nm,sex,'age_missing')
                    assert total==vals.sum(),(yr,nm,sex,'nonzero_residual')
                    zero_residual.append([int(yr),key,sex,vals[vals.isna()].index.tolist()])
                    vals=vals.fillna(0)
                assert vals.sum()==total,(yr,nm,sex,'population_sum')
                rows.append(dict(year=yr,key=key,sex=sex,population=total,**{'0-19':vals['15-19세'],**{b:vals[b+'세'] for b in bands[1:-1]},'85+':vals.iloc[-4:].sum()}))
    pop=pd.DataFrame(rows).groupby(['year','key','sex'],as_index=False)[['population']+bands].sum()
    assert not (set(pop.key)-set(p.key)),set(pop.key)-set(p.key)
    x=p[p.sex.isin(['남자','여자'])].merge(pop,on=['year','key','sex'],validate='one_to_one',how='left')
    assert x[bands].notna().all().all(),'population key missing'
    nat=pop.groupby(['year','sex'])[bands].sum()
    idx=pd.MultiIndex.from_frame(x[['year','sex']])
    rate=(ca/ex).reindex(idx).to_numpy()
    uptake=(ex/nat).reindex(idx).to_numpy()
    estimated=x[bands].to_numpy()*uptake
    estimated*= (x.examinees.to_numpy()/estimated.sum(axis=1))[:,None]
    assert np.allclose(estimated.sum(axis=1),x.examinees)
    sexrate=p[p.sex.isin(['남자','여자'])].groupby(['year','sex'])[['cases','examinees']].sum()
    x['E_sex']=x.examinees.to_numpy()*(sexrate.cases/sexrate.examinees).reindex(idx).to_numpy()
    x['E_raw']=(estimated*rate).sum(axis=1)
    x['E_pop_raw']=(x[bands].to_numpy()*(ca/nat).reindex(idx).to_numpy()).sum(axis=1)
    x['pop80']=x['80-84']+x['85+']
    result=x.groupby(['year','key'],as_index=False)[['cases','examinees','population','pop80','E_sex','E_raw','E_pop_raw']].sum()
    result['E_std']=result.E_raw*result.groupby('year').cases.transform('sum')/result.groupby('year').E_raw.transform('sum')
    result['E_pop']=result.E_pop_raw*result.groupby('year').cases.transform('sum')/result.groupby('year').E_pop_raw.transform('sum')
    result['E']=result.examinees*result.groupby('year').cases.transform('sum')/result.groupby('year').examinees.transform('sum')
    result['pop80_share_raw']=100*result.pop80/result.population
    assert (result[['E','E_std','E_pop']]>0).all().all()
    assert np.allclose(result.groupby('year').E_std.sum(),result.groupby('year').cases.sum())
    assert np.allclose(result.groupby('year').E_sex.sum(),result.groupby('year').cases.sum())
    result.to_csv(OUT/'ANEM_Estd.csv',index=False)
    audit['cred']['E_ready']=False
    audit['cred']['E_sex_arithmetic_validated']=True
    audit['cred']['E_age_proxy_main_sexE_crude_sensitivity']=True
    audit['population_source_sha256']=hashes
    audit['population_zero_residual_cells']=zero_residual
    audit['national_zero_residual_cells']=national_zero_residual
    audit['inactive_population_blocks']=inactive_population
    audit['age_band_count']=len(bands)
    audit['expected_method']='National sex-age screening uptake applied to local population; rescaled to observed local sex-specific examinees; national sex-age known-disease rates; annual total calibration. Under-20 uses 15-19 population proxy. Not individual-level standardization.'
    (OUT/'numbers_anem_source.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2)+'\n')
    print('E_sex arithmetic PASS; age proxy sensitivity only; F0 and model_ready remain false')

if __name__=='__main__':
    main()
    build_expected()
