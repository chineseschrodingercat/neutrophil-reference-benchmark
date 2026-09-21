"""Reconcile barcode-level results into donor/library summaries without tuning."""
from pathlib import Path
import json,sys,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
INTERIM='--interim' in sys.argv
OUT=ROOT/('tables_interim' if INTERIM else 'tables');OUT.mkdir(exist_ok=True)
SAMPLES=json.loads((ROOT/'sample_manifest.json').read_text())
METHODS=['M4_anchor','CellTypist_Low','CellTypist_High','SingleR_best','SingleR_pruned']

def aligned(a,b):
    assert len(a)==len(b) and a.barcode.astype(str).equals(b.barcode.astype(str))

def assignments(d,sr):
    out={k:d[k+'_accepted'].to_numpy(bool) for k in METHODS[:3]}
    out['SingleR_best']=sr.SingleR_label.eq('Neutrophils').to_numpy()
    out['SingleR_pruned']=sr.SingleR_pruned.eq('Neutrophils').to_numpy()
    return out

def describe_method(meta,stratum,mask,assignments,sr):
    rows=[];n=int(mask.sum())
    for method,a in assignments.items():
        accept=int((mask&a).sum())
        rows.append({**meta,'stratum':stratum,'method':method,'n_denominator':n,'n_neutrophil_calls':accept,'fraction':accept/n if n else np.nan,'n_rejected_or_other':n-accept,'n_native_unknown':int((mask&sr.SingleR_pruned.eq('unknown')).sum()) if method=='SingleR_pruned' else 0})
    return rows

def main():
    stages=[];method=[];depth=[];source=[];legacy=[];pending=[];lineage=[]
    for s in SAMPLES:
        gsm=s['GSM'];title=s['title']
        meta={'study':s['study'],'GSM':gsm,'title':title,'donor':title.split('_')[1] if s['study']=='GSE188288' else gsm,'preparation':title.split('_')[0] if s['study']=='GSE188288' else ('PMN_healthy' if 'healthy' in title else 'PMN_tumor_burden')}
        d=pd.read_csv(ROOT/'annotations_v3_official_celltypist'/(gsm+'_depth1.0.tsv.gz'),sep='\t')
        old=pd.read_csv(ROOT/'annotations_v2_gene_symbols'/(gsm+'_depth1.0.tsv.gz'),sep='\t');aligned(d,old)
        for m in METHODS[1:3]:legacy.append({**meta,'method':m,'n_frozen_qc':int(d.qc_pass_at_depth.sum()),'n_label_changes':int(((d[m+'_label']!=old[m+'_label'])&d.qc_pass_at_depth).sum()),'old_neut':int(old[m+'_accepted'].sum()),'corrected_neut':int(d[m+'_accepted'].sum())})
        r=ROOT/'R_results'/gsm
        if not (r/'complete.json').exists() and (ROOT/'R_results_additional'/gsm/'complete.json').exists():
            r=ROOT/'R_results_additional'/gsm
        if not (r/'complete.json').exists():
            pending.append(gsm)
            continue
        sr=pd.read_csv(r/'SingleR_depth1.tsv.gz',sep='\t');aligned(d,sr)
        dbl=pd.read_csv(r/'scDblFinder.tsv',sep='\t');aligned(d,dbl)
        qc=d.qc_pass_at_depth.to_numpy(bool)
        if s['study']=='GSE188288':
            ed=pd.read_csv(r/'emptydrops_candidates.tsv',sep='\t');aligned(d,ed)
            called=ed.emptydrops_pass.fillna(False).to_numpy(bool)
        else:called=np.ones(len(d),bool)
        singlet=dbl.scDblFinder_class.eq('singlet').to_numpy()
        doublet=dbl.scDblFinder_class.eq('doublet').to_numpy()
        assert not (singlet&doublet).any()
        assert not ((singlet|doublet)&~(qc&called)).any()
        a=assignments(d,sr)
        for name,mask in [('frozen_QC',qc),('frozen_QC_called',qc&called),('frozen_QC_called_singlet',qc&singlet)]:
            method+=describe_method(meta,name,mask,a,sr)
        stage={**meta,'R_output_directory':str(r.relative_to(ROOT)),'candidate_barcodes':len(d),'frozen_qc':int(qc.sum()),'called_frozen_qc':int((qc&called).sum()),'scDblFinder_singlets':int(singlet.sum()),'scDblFinder_doublets':int(doublet.sum()),'doublet_unassessed':int((~(singlet|doublet)).sum()),'provided_filtered_matrix':s['study']=='GSE163834'}
        for label,n in sr.loc[qc,'SingleR_pruned'].value_counts().items():lineage.append({**meta,'stratum':'frozen_QC','SingleR_pruned_label':label,'n':int(n)})
        for f in [1.,.5,.25]:
            df=pd.read_csv(ROOT/'annotations_v3_official_celltypist'/(gsm+'_depth'+str(f)+'.tsv.gz'),sep='\t')
            sf=pd.read_csv(r/('SingleR_depth'+format(f,'g')+'.tsv.gz'),sep='\t');aligned(df,sf);aligned(d,df)
            qcf=df.qc_pass_at_depth.to_numpy(bool)
            assert np.array_equal(qcf,sf.SingleR_label.ne('QC_fail').to_numpy())
            for m,aa in assignments(df,sf).items():
                assert not (aa&~qcf).any()
                depth.append({**meta,'molecule_fraction':f,'method':m,'n_original_frozen_qc':int(qc.sum()),'n_qc_at_depth':int(qcf.sum()),'n_qc_at_depth_from_original':int((qcf&qc).sum()),'n_neut_at_depth':int(aa.sum()),'n_neut_from_original_qc':int((aa&qc).sum()),'conditional_fraction':float(aa[qcf].mean()) if qcf.any() else np.nan,'unconditional_fraction_original_qc':float(aa[qc].mean()) if qc.any() else np.nan})
        if s['study']=='GSE188288':
            sd=pd.read_csv(ROOT/'source_compatible_annotations'/(gsm+'.tsv.gz'),sep='\t');aligned(d,sd)
            ss=pd.read_csv(ROOT/'source_compatible_singleR'/(gsm+'.tsv.gz'),sep='\t');aligned(d,ss)
            sq=sd.source_compatible_qc_pass.to_numpy(bool)
            assert np.array_equal(sq,ss.source_compatible_qc_pass.to_numpy(bool))
            sa={k:sd[k+'_accepted_source_qc'].to_numpy(bool) for k in METHODS[:3]}
            sa['SingleR_best']=ss.SingleR_label.eq('Neutrophils').to_numpy();sa['SingleR_pruned']=ss.SingleR_pruned.eq('Neutrophils').to_numpy()
            for name,mask in [('source_QC',sq),('source_QC_called',sq&called),('source_QC_prior_assessed_singlets',sq&singlet)]:
                source+=describe_method(meta,name,mask,sa,ss)
            stage.update({'source_compatible_qc':int(sq.sum()),'qc_intersection':int((sq&qc).sum()),'source_only_qc':int((sq&~qc).sum()),'frozen_only_qc':int((~sq&qc).sum()),'source_qc_called':int((sq&called).sum()),'source_qc_doublet_unassessed':int((sq&~(singlet|doublet)).sum()),'source_SingleR_pruned_neut':int(sa['SingleR_pruned'].sum()),'source_SingleR_neut_retained_frozenQC':int((sa['SingleR_pruned']&qc).sum()),'source_SingleR_neut_retained_called':int((sa['SingleR_pruned']&called).sum())})
            for label,n in ss.loc[sq,'SingleR_pruned'].value_counts().items():lineage.append({**meta,'stratum':'source_QC','SingleR_pruned_label':label,'n':int(n)})
        stages.append(stage)
    if pending and not INTERIM:raise RuntimeError('Incomplete R outputs: '+','.join(pending))
    pd.DataFrame(stages).to_csv(OUT/'pipeline_stages_by_library.tsv',sep='\t',index=False)
    mt=pd.DataFrame(method);mt.to_csv(OUT/'method_comparison_by_library.tsv',sep='\t',index=False)
    dt=pd.DataFrame(depth);dt.to_csv(OUT/'depth_by_library.tsv',sep='\t',index=False)
    st=pd.DataFrame(source);st.to_csv(OUT/'source_QC_method_comparison.tsv',sep='\t',index=False)
    pd.DataFrame(legacy).to_csv(OUT/'celltypist_implementation_changes_new_cohorts.tsv',sep='\t',index=False)
    pd.DataFrame(lineage).to_csv(OUT/'SingleR_lineage_distribution.tsv',sep='\t',index=False)
    donor_summaries=[]
    for table in [mt,st]:
        for keys,sub in table.groupby(['study','preparation','stratum','method'],dropna=False):
            donor_summaries.append(dict(zip(['study','preparation','stratum','method'],keys))|{'n_libraries':len(sub),'n_identified_donors':sub.donor.nunique() if keys[0]=='GSE188288' else np.nan,'mean_fraction_equal_library_weight':sub.fraction.mean(),'median_fraction':sub.fraction.median(),'min_fraction':sub.fraction.min(),'max_fraction':sub.fraction.max(),'pooled_fraction_descriptive_only':sub.n_neutrophil_calls.sum()/sub.n_denominator.sum() if sub.n_denominator.sum() else np.nan})
    pd.DataFrame(donor_summaries).to_csv(OUT/'donor_level_summary.tsv',sep='\t',index=False)
    contrasts=[]
    for table,stratum in [(mt,'frozen_QC'),(st,'source_QC')]:
        f=table[(table.study=='GSE188288')&(table.stratum==stratum)]
        for donor,sub in f.groupby('donor'):
            for m,ms in sub.groupby('method'):
                vals=ms.set_index('preparation').fraction
                if {'Gran','Neut'}<=set(vals.index):contrasts.append({'donor':donor,'stratum':stratum,'method':m,'contrast':'Gran_minus_Neut','difference_percentage_points':100*(vals.Gran-vals.Neut)})
            wb=sub[sub.preparation=='WB'].set_index('method')
            if {'SingleR_pruned','M4_anchor'}<=set(wb.index):contrasts.append({'donor':donor,'stratum':stratum,'method':'SingleR_pruned_minus_M4','contrast':'WB_annotation_difference','difference_percentage_points':100*(wb.loc['SingleR_pruned','fraction']-wb.loc['M4_anchor','fraction'])})
    pd.DataFrame(contrasts).to_csv(OUT/'donor_level_contrasts.tsv',sep='\t',index=False)
    audit={'expected_libraries':len(SAMPLES),'complete_libraries':len(stages),'pending':pending,'barcode_order_reconciled':True,'depth_QC_R_Python_agree':True,'all_assignment_masks_within_QC':True,'donor_summary_uses_equal_library_weight':True,'GSE163834_donor_count_unresolved':True,'functional_values_read':False}
    (OUT/'reconciliation.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit))
    print(pd.DataFrame(donor_summaries).query("preparation=='Neut' and stratum in ['frozen_QC','source_QC']").to_string(index=False))

if __name__=='__main__':main()
