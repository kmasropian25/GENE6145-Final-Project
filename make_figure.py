import csv,sys,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=list(csv.DictReader(open('results/HN002-T2.vaf.tsv'),delimiter='\t'))
keep=[float(r['VAF']) for r in R if r['PASS']=='1']; drop=[float(r['VAF']) for r in R if r['PASS']=='0']
fig,ax=plt.subplots(figsize=(7,3.4),dpi=200)
ax.hist([keep,drop],bins=[i*.02 for i in range(38)],stacked=True,color=['#2a78d6','#c3c2b7'],
        label=[f'Passed ({len(keep):,})',f'Removed ({len(drop):,})'],rwidth=.88)
ax.axvline(.435,color='#52514e',lw=1,ls='--'); ax.text(.445,.62,'expected clonal\nVAF 0.435',transform=ax.get_xaxis_transform(),fontsize=8,color='#52514e')
ax.set_xlabel('Tumor variant allele fraction'); ax.set_ylabel('Biallelic SNV calls')
for s in ('top','right'): ax.spines[s].set_visible(False)
ax.grid(axis='y',color='#e1e0d9',lw=.6); ax.set_axisbelow(True); ax.legend(frameon=False,fontsize=8)
fig.tight_layout(); fig.savefig('vaf_histogram.png')
