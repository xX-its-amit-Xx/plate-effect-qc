# Literature (with how each source was read)

Read-method tags: `ABSTRACT` = abstract read through PubMed (record and DOI resolved); `NOT READ` = cited from
background knowledge, not opened in this project. A resolving identifier does not prove a paper supports the
sentence that cites it; the tag says how much was actually read.

| Source | Used for | Read |
|---|---|---|
| Brideau C, Gunter B, Pikounis B, Liaw A (2003) Improved statistical methods for hit selection in HTS. *J Biomol Screen* 8:634-647. [10.1177/1087057103258285](https://doi.org/10.1177/1087057103258285) (PMID 14711389) | B-score / hit selection context | ABSTRACT (the abstract does not itself define the B-score; the definition used here is the common one and rests on NOT READ full text) |
| Malo N et al. (2006) Statistical practice in HTS data analysis. *Nat Biotechnol* 24:167-175. [10.1038/nbt1186](https://doi.org/10.1038/nbt1186) (PMID 16465162) | positional effects of wells within plates, thresholds, error rates | ABSTRACT |
| Makarenkov V et al. (2007) An efficient method for the detection and elimination of systematic error in HTS. *Bioinformatics* 23:1648-1657. [10.1093/bioinformatics/btm145](https://doi.org/10.1093/bioinformatics/btm145) (PMID 17463024) | "well correction" (a different idea from our `well_stack`: it corrects the distribution within wells across plates; ours is a simpler per-well median reference, not their algorithm) | ABSTRACT |
| Dragiev P, Nadon R, Makarenkov V (2011) Systematic error detection in experimental HTS. *BMC Bioinformatics* 12:25. [10.1186/1471-2105-12-25](https://doi.org/10.1186/1471-2105-12-25) (PMID 21247425) | the rationale that correction methods add bias to clean data, so test for systematic error first (our `conditional_polish` uses an ANOVA F-test on ranks; the paper compares chi-square, t-test and Kolmogorov-Smirnov tests — ours is *inspired by*, not a copy of, their procedure) | ABSTRACT |
| Chandrasekaran SN et al. (2024) Three million images and morphological profiles of cells treated with matched chemical and genetic perturbations (CPJUMP1). *Nat Methods* 21:1114-1121. [10.1038/s41592-024-02241-6](https://doi.org/10.1038/s41592-024-02241-6) (PMID 38594452) | the public Cell Painting resource whose family of data we use (JUMP-Cell Painting consortium) | ABSTRACT |
| Moran PAP (1950) Notes on continuous stochastic phenomena. *Biometrika* 37:17-23 | Moran's I | NOT READ |
| Cleveland WS (1979) Robust locally weighted regression and smoothing scatterplots. *J Am Stat Assoc* 74:829-836 | LOESS | NOT READ |
| Tukey JW (1977) *Exploratory Data Analysis*. Addison-Wesley | median polish | NOT READ |

**Not found / not done.** A "recent methods" sweep (newer matrix-factorisation, Gaussian-process or deep-learning
plate-effect corrections) has **not** been done to full-text depth; `lowrank_svd` and `dct_surface` are generic
techniques in the spirit of such methods, not reimplementations of named recent papers. Listed as the next
literature task rather than claimed.
