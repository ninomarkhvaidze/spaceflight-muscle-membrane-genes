# Membrane-gene panels in mouse soleus vs tibialis anterior after spaceflight

A targeted re-analysis of public NASA GeneLab bulk RNA-seq data (Rodent Research-23, 38 days of spaceflight). It asks whether genes encoding calcium-handling proteins, mechanosensitive channels and excitability channels (Na+, K+, Cl-) respond differently in two hindlimb muscles: the slow, postural **soleus** and the faster **tibialis anterior (TA)**.

**Status:** independent exploratory analysis, not peer reviewed | **Date:** December 2026

## Data (not included in this repository)

Both data sets are public in the NASA Open Science Data Repository (OSDR):

| Muscle | OSD ID | GeneLab ID | File used |
|---|---|---|---|
| Soleus | OSD-770 | GLDS-673 | `GLDS-673_rna_seq_differential_expression_GLbulkRNAseq.csv` |
| Tibialis anterior | OSD-576 | GLDS-570 | `GLDS-570_rna_seq_differential_expression_GLbulkRNAseq.csv` |

Each data set has 27 mice: 9 spaceflight, 9 habitat ground control (GC) and 9 vivarium control (VIV). I did **not** re-process the raw reads. I used NASA's processed differential-expression tables (DESeq2), in which `Log2fc_(Space Flight)v(Ground Control)` is log2(flight / ground control).

## Question and design

Do membrane-gene panels defined **in advance** (before looking at results) change after spaceflight, and does the response differ between soleus and TA?

Panels (gene symbols, mouse):

- **Calcium handling (28 expressed genes):** Atp2a1/2/3, Pln, Sln, Ryr1/2/3, Casq1/2, Cacna1s, Cacnb1, Cacng1, Cacna2d1, Stac3, Jph1/2, Trdn, Jsrp1, Stim1/2, Orai1/2/3, Atp2b1/4, Slc8a1/3
- **Mechanosensitive channels (15 soleus / 14 TA expressed):** Piezo1/2, Trpv1/2/4, Trpc1/3/6, Trpa1, Trpm7, Tmem63a/b, Kcnk2/4/10, Pkd2, Asic1/2/3
- **Excitability channels (70 soleus / 66 TA expressed):** Clcn1/2/ka/kb plus voltage-gated Na+ (Scn*), K+ (Kcn*), HCN (Hcn*) channel genes, matched by gene-symbol pattern; a gene in the mechanosensitive list is counted there only.

Definitions:

- *Expressed:* mean normalised count >= 10 in at least one group.
- *Significant (relaxed):* adjusted p < 0.05. *Strict:* adjusted p < 0.05 and |log2FC| > 1.5.
- *Panel enrichment:* Fisher exact test of panel genes vs all other expressed genes, Bonferroni-corrected for 6 tests.
- *Between-muscle difference:* exploratory z-test on the difference of the two log2FCs (standard error recovered from the Wald statistic), BH-adjusted. The two muscles come from the same animals, so this is approximate.
- *Housing check:* a significant panel gene is flagged if GC vs VIV is also significant, because the flight vs GC change may then reflect housing or euthanasia timing and not microgravity alone.

## Main results

| Panel | Soleus significant | TA significant |
|---|---|---|
| Calcium handling | 13 / 28 | 0 / 28 |
| Mechanosensitive | 4 / 15 | 1 / 14 |
| Excitability | 25 / 70 | 4 / 66 |

- Soleus is changed far more broadly overall: 4,915 of 21,901 annotated genes (adjusted p < 0.05) vs 1,696 of 18,871 in TA.
- Because of this, **no panel is significantly enriched** relative to the rest of the genome (Bonferroni p 0.40-1.0). The panel results mainly reflect the larger overall soleus response.
- Soleus and TA log2FCs are only weakly correlated across panel genes (Spearman rho = 0.17, p = 0.08, n = 102).
- 17 panel genes differ significantly between muscles (exploratory). The largest is **Pln** (log2FC -3.49 in soleus, -0.26 in TA); others include Sln, Atp2a2, Stim2 and Scn2a.
- A gene being significant in soleus but not in TA does not by itself show that the muscles differ. Only the 17 genes in the between-muscle test show that.
- **Housing flags (soleus):** Cacnb1, Piezo2, Pkd2, Pln, Scn2a also differ between GC and VIV, so their flight effect should be interpreted with caution.
- Sanity check: the TA results reproduce the direction of Nmrk2 (down) and Pnmt (up) reported in the TA preprint cited below.

## Limitations

- RNA levels only; changes in mRNA do not prove changes in protein or in muscle function.
- Bulk tissue RNA mixes muscle fibres, nerves, vessels and immune cells; some genes (e.g. neuronal-type channels) may come mainly from non-fibre cells.
- Panels were defined by protein family, not by proven muscle role.
- Flight and GC animals were euthanised on different days than VIV animals, and the housing check is only a partial control.
- The two muscles are from the same mission but separate data sets, processed separately by NASA; the between-muscle test is approximate.
- Exploratory analysis with a small number of animals (9 per group).

## Files

- `membrane_panel_analysis.py` - the full analysis script
- `panel_gene_results.csv` - per-gene results for both muscles
- `panel_summary_by_muscle.csv` - panel-level counts and enrichment tests
- `analysis_log.txt` - console output of the run
- `fig1_heatmap.png`, `fig2_scatter.png`, `fig3_counts.png` - figures

## How to reproduce

Download the two differential-expression CSV files from OSDR (OSD-770 and OSD-576), place them next to the script and run (Python 3 with pandas, numpy, scipy, matplotlib):

```
python membrane_panel_analysis.py GLDS-673_rna_seq_differential_expression_GLbulkRNAseq.csv GLDS-570_rna_seq_differential_expression_GLbulkRNAseq.csv results
```

## Related work

- Shah et al., preprint, transcriptomic signatures in TA muscle (OSD-576), immune and metabolic focus
- Sandona et al., 2012, ion channels in mouse muscle after the MDS spaceflight mission
- NASA OSDR dataset records OSD-770 and OSD-576

## Acknowledgements

Data: NASA Open Science Data Repository (GeneLab). Code written with the assistance of Claude (Anthropic); analysis choices, interpretation and any errors are my responsibility.
