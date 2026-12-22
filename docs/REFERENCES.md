# References by pipeline step

BibTeX entries are in `references.bib` (repository root); versions are in `SOFTWARE.md`.

## Unmixing

* **AutoSpectral: per-cell autofluorescence matching.** Burton OT, Bücken L, De Vuyst L, Humblet-Baron S, De Leon ALM, Khan S, et al. AutoSpectral improves spectral flow cytometry accuracy through optimised spectral unmixing and autofluorescence-matching at the cellular level. *bioRxiv* 2025. Preprint, version 1, 27 October 2025 (not peer reviewed). [doi:10.1101/2025.10.27.684855](https://doi.org/10.1101/2025.10.27.684855)
* **least-squares unmixing of spectral data incl. weighted variant (background).** Novo D, Grégori G, Rajwa B. Generalized unmixing model for multispectral flow cytometry utilizing nonsquare compensation matrices. *Cytometry Part A* 2013; 83A(5):508–520. [doi:10.1002/cyto.a.22272](https://doi.org/10.1002/cyto.a.22272) · PMID 23526804
* **Sony spectral flow cytometry: principle of the instrument software.** Futamura K, Sekino M, Hata A, Ikebuchi R, Nakanishi Y, Egawa G, et al. Novel full‐spectral flow cytometry with multiple spectrally‐adjacent fluorescent proteins and fluorochromes and visualization of in vivo cellular movement. *Cytometry Part A* 2015; 87(9):830–842. [doi:10.1002/cyto.a.22725](https://doi.org/10.1002/cyto.a.22725) · PMID 26217952

## Gating

* **biexponential/logicle-type display scale of FlowJo gates.** Parks DR, Roederer M, Moore WA. A new “Logicle” display method avoids deceptive effects of logarithmic scaling for low signals and compensated data. *Cytometry Part A* 2006; 69A(6):541–551. [doi:10.1002/cyto.a.20258](https://doi.org/10.1002/cyto.a.20258) · PMID 16604519
* **FlowKit: FlowJo workspaces and gates in Python.** White S, Quinn J, Enzor J, Staats J, Mosier SM, Almarode J, et al. FlowKit: A Python Toolkit for Integrated Manual and Automated Cytometry Analysis Workflows. *Frontiers in Immunology* 2021; 12:768541. [doi:10.3389/fimmu.2021.768541](https://doi.org/10.3389/fimmu.2021.768541) · PMID 34804056
* **CytoML: FlowJo workspaces in R.** Finak G, Jiang W, Gottardo R. CytoML for cross‐platform cytometry data sharing. *Cytometry Part A* 2018; 93(12):1189–1196. [doi:10.1002/cyto.a.23663](https://doi.org/10.1002/cyto.a.23663) · PMID 30551257
* **flowCore: FCS I/O in R.** Hahne F, LeMeur N, Brinkman RR, Ellis B, Haaland P, Sarkar D, et al. flowCore: a Bioconductor package for high throughput flow cytometry. *BMC Bioinformatics* 2009; 10(1):106. [doi:10.1186/1471-2105-10-106](https://doi.org/10.1186/1471-2105-10-106) · PMID 19358741

## Transformation

* **parameter-dependent transformations incl. arcsinh.** Finak G, Perez JM, Weng A, Gottardo R. Optimizing transformations for automated, high throughput analysis of flow cytometry data. *BMC Bioinformatics* 2010; 11(1):546. [doi:10.1186/1471-2105-11-546](https://doi.org/10.1186/1471-2105-11-546) · PMID 21050468
* **robust SD = 1.4826 x MAD.** Rousseeuw PJ, Croux C. Alternatives to the Median Absolute Deviation. *Journal of the American Statistical Association* 1993; 88(424):1273–1283. [doi:10.1080/01621459.1993.10476408](https://doi.org/10.1080/01621459.1993.10476408)

## Artefact removal

* **k-means (Lloyd iterations).** Lloyd S. Least squares quantization in PCM. *IEEE Transactions on Information Theory* 1982; 28(2):129–137. [doi:10.1109/tit.1982.1056489](https://doi.org/10.1109/tit.1982.1056489)
* **k-means++ seeding (scikit-learn default).** Arthur D, Vassilvitskii S. k-means++: the advantages of careful seeding. *Proceedings of the Eighteenth Annual ACM-SIAM Symposium on Discrete Algorithms (SODA 2007)* 2007; 1027–1035.

## Clustering

* **FlowSOM.** Van Gassen S, Callebaut B, Van Helden MJ, Lambrecht BN, Demeester P, Dhaene T, et al. FlowSOM: Using self-organizing maps for visualization and interpretation of cytometry data. *Cytometry Part A* 2015; 87(7):636–645. [doi:10.1002/cyto.a.22625](https://doi.org/10.1002/cyto.a.22625) · PMID 25573116
* **FlowSOM Python implementation.** Couckuyt A, Rombaut B, Saeys Y, Van Gassen S. Efficient cytometry analysis with FlowSOM in Python boosts interoperability with other single-cell tools. *Bioinformatics* 2024; 40(4):btae179. [doi:10.1093/bioinformatics/btae179](https://doi.org/10.1093/bioinformatics/btae179) · PMID 38632080
* **Ward linkage of SOM nodes.** Ward JH. Hierarchical Grouping to Optimize an Objective Function. *Journal of the American Statistical Association* 1963; 58(301):236–244. [doi:10.1080/01621459.1963.10500845](https://doi.org/10.1080/01621459.1963.10500845)
* **Leiden algorithm.** Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 2019; 9(1):5233. [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z) · PMID 30914743
* **Scanpy.** Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 2018; 19(1):15. [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0) · PMID 29409532
* **anndata.** Virshup I, Rybakov S, Theis FJ, Angerer P, Wolf FA. anndata: Access and store annotated data matrices. *Journal of Open Source Software* 2024; 9(101):4371. [doi:10.21105/joss.04371](https://doi.org/10.21105/joss.04371)
* **ConsensusClusterPlus.** Wilkerson MD, Hayes DN. ConsensusClusterPlus: a class discovery tool with confidence assessments and item tracking. *Bioinformatics* 2010; 26(12):1572–1573. [doi:10.1093/bioinformatics/btq170](https://doi.org/10.1093/bioinformatics/btq170) · PMID 20427518
* **consensus clustering (method).** Monti S, Tamayo P, Mesirov J, Golub T. Consensus Clustering: A Resampling-Based Method for Class Discovery and Visualization of Gene Expression Microarray Data. *Machine Learning* 2003; 52(1-2):91–118. [doi:10.1023/a:1023949509487](https://doi.org/10.1023/a:1023949509487)
* **igraph (Leiden implementation actually executed).** Csárdi G, Nepusz T. The igraph software package for complex network research. *InterJournal, Complex Systems* 2006; 1695. <https://igraph.org>

## Batch alignment

* **cyCombine.** Pedersen CB, Dam SH, Barnkob MB, Leipold MD, Purroy N, Rassenti LZ, et al. cyCombine allows for robust integration of single-cell cytometry datasets within and across technologies. *Nature Communications* 2022; 13(1):1698. [doi:10.1038/s41467-022-29383-5](https://doi.org/10.1038/s41467-022-29383-5) · PMID 35361793
* **ComBat, called by cyCombine.** Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 2007; 8(1):118–127. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037) · PMID 16632515
* **sva package (provides ComBat).** Leek JT, Johnson WE, Parker HS, Jaffe AE, Storey JD. The sva package for removing batch effects and other unwanted variation in high-throughput experiments. *Bioinformatics* 2012; 28(6):882–883. [doi:10.1093/bioinformatics/bts034](https://doi.org/10.1093/bioinformatics/bts034) · PMID 22257669
* **kohonen SOM, called by cyCombine.** Wehrens R, Kruisselbrink J. Flexible Self-Organizing Maps in kohonen 3.0. *Journal of Statistical Software* 2018; 87(7):1–18. [doi:10.18637/jss.v087.i07](https://doi.org/10.18637/jss.v087.i07)

## Projection of one MAC run

* **k-nearest-neighbour label transfer (k = 15).** Cover T, Hart P. Nearest neighbor pattern classification. *IEEE Transactions on Information Theory* 1967; 13(1):21–27. [doi:10.1109/tit.1967.1053964](https://doi.org/10.1109/tit.1967.1053964)

## Thresholds

* **EM estimation of two-component Gaussian mixtures.** Dempster AP, Laird NM, Rubin DB. Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 1977; 39(1):1–22. [doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)

## Visualisation

* **UMAP (software).** McInnes L, Healy J, Saul N, Großberger L. UMAP: Uniform Manifold Approximation and Projection. *Journal of Open Source Software* 2018; 3(29):861. [doi:10.21105/joss.00861](https://doi.org/10.21105/joss.00861)
* **UMAP (algorithm).** McInnes L, Healy J, Melville J. UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction. *arXiv:1802.03426* 2018. [doi:10.48550/arXiv.1802.03426](https://doi.org/10.48550/arXiv.1802.03426)

## Annotation

These sources describe the cell types. The gates and cluster labels used here are operational definitions of this project. In particular, the IE-TRM phenotype (CD94+ CD39+ CD103-high within CD8 TRM) is not taken from these papers.

* **intestinal macrophage subsets Mf1-Mf4.** Bujko A, Atlasy N, Landsverk OJB, Richter L, Yaqub S, Horneland R, et al. Transcriptional and functional profiling defines human small intestinal macrophage subsets. *Journal of Experimental Medicine* 2018; 215(2):441–458. [doi:10.1084/jem.20170057](https://doi.org/10.1084/jem.20170057) · PMID 29273642
* **CD45-negative intestinal plasma cells.** Landsverk OJB, Snir O, Casado RB, Richter L, Mold JE, Réu P, et al. Antibody-secreting plasma cells persist for decades in human intestine. *Journal of Experimental Medicine* 2017; 214(2):309–317. [doi:10.1084/jem.20161590](https://doi.org/10.1084/jem.20161590) · PMID 28104812
* **CD45 down-regulation with plasma-cell maturation.** Pellat-Deceunynck C, Bataille R. Normal and malignant human plasma cells: proliferation, differentiation, and expansions in relation to CD45 expression. *Blood Cells, Molecules, and Diseases* 2004; 32(2):293–301. [doi:10.1016/j.bcmd.2003.12.001](https://doi.org/10.1016/j.bcmd.2003.12.001) · PMID 15003821
* **CD69+ tissue-resident memory T cells.** Kumar BV, Ma W, Miron M, Granot T, Guyer RS, Carpenter DJ, et al. Human Tissue-Resident Memory T Cells Are Defined by Core Transcriptional and Functional Signatures in Lymphoid and Mucosal Sites. *Cell Reports* 2017; 20(12):2921–2934. [doi:10.1016/j.celrep.2017.08.078](https://doi.org/10.1016/j.celrep.2017.08.078) · PMID 28930685
* **CD8 Trm in human small intestine.** Bartolomé-Casado R, Landsverk OJB, Chauhan SK, Richter L, Phung D, Greiff V, et al. Resident memory CD8 T cells persist for years in human small intestine. *Journal of Experimental Medicine* 2019; 216(10):2412–2426. [doi:10.1084/jem.20190414](https://doi.org/10.1084/jem.20190414) · PMID 31337737
* **innate lymphoid cells.** Vivier E, Artis D, Colonna M, Diefenbach A, Di Santo JP, Eberl G, et al. Innate Lymphoid Cells: 10 Years On. *Cell* 2018; 174(5):1054–1066. [doi:10.1016/j.cell.2018.07.017](https://doi.org/10.1016/j.cell.2018.07.017) · PMID 30142344

## Clinical classification

This is the original classification. The score used here leaves out the papilla, which is a modification.

* **Spigelman stages 0-IV.** Spigelman AD, Williams CB, Talbot IC, Domizio P, Phillips RKS. Upper gastrointestinal cancer in patients with familial adenomatous polyposis. *The Lancet* 1989; 334(8666):783–785. [doi:10.1016/s0140-6736(89)90840-4](https://doi.org/10.1016/s0140-6736(89)90840-4) · PMID 2571019

## Statistics

* **paired signed-rank test.** Wilcoxon F. Individual Comparisons by Ranking Methods. *Biometrics Bulletin* 1945; 1(6):80–83. [doi:10.2307/3001968](https://doi.org/10.2307/3001968)
* **matched-pairs rank-biserial correlation.** Kerby DS. The Simple Difference Formula: An Approach to Teaching Nonparametric Correlation. *Comprehensive Psychology* 2014; 3:11.IT.3.1. [doi:10.2466/11.it.3.1](https://doi.org/10.2466/11.it.3.1)
* **bootstrap (percentile intervals).** Efron B. Bootstrap Methods: Another Look at the Jackknife. *The Annals of Statistics* 1979; 7(1):1–26. [doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552)
* **rank-sum test.** Mann HB, Whitney DR. On a Test of Whether one of Two Random Variables is Stochastically Larger than the Other. *The Annals of Mathematical Statistics* 1947; 18(1):50–60. [doi:10.1214/aoms/1177730491](https://doi.org/10.1214/aoms/1177730491)
* **Cliff's delta.** Cliff N. Dominance statistics: Ordinal analyses to answer ordinal questions. *Psychological Bulletin* 1993; 114(3):494–509. [doi:10.1037/0033-2909.114.3.494](https://doi.org/10.1037/0033-2909.114.3.494)
* **BCa bootstrap interval for Cliff's delta.** Efron B. Better Bootstrap Confidence Intervals. *Journal of the American Statistical Association* 1987; 82(397):171–185. [doi:10.1080/01621459.1987.10478410](https://doi.org/10.1080/01621459.1987.10478410)
* **rank correlation.** Spearman C. The Proof and Measurement of Association between Two Things. *The American Journal of Psychology* 1904; 15(1):72–101. [doi:10.2307/1412159](https://doi.org/10.2307/1412159)
* **partial Spearman correlation = regression on ranks.** Conover WJ, Iman RL. Rank Transformations as a Bridge between Parametric and Nonparametric Statistics. *The American Statistician* 1981; 35(3):124–129. [doi:10.1080/00031305.1981.10479327](https://doi.org/10.1080/00031305.1981.10479327)
* **partial rank correlation, definition and t test.** Kim S. ppcor: An R Package for a Fast Calculation to Semi-partial Correlation Coefficients. *Communications for Statistical Applications and Methods* 2015; 22(6):665–674. [doi:10.5351/csam.2015.22.6.665](https://doi.org/10.5351/csam.2015.22.6.665) · PMID 26688802
* **k-sample rank test.** Kruskal WH, Wallis WA. Use of Ranks in One-Criterion Variance Analysis. *Journal of the American Statistical Association* 1952; 47(260):583–621. [doi:10.1080/01621459.1952.10483441](https://doi.org/10.1080/01621459.1952.10483441)
* **pairwise comparisons after Kruskal-Wallis.** Dunn OJ. Multiple Comparisons Using Rank Sums. *Technometrics* 1964; 6(3):241–252. [doi:10.1080/00401706.1964.10490181](https://doi.org/10.1080/00401706.1964.10490181)
* **Fisher's exact test.** Fisher RA. The Logic of Inductive Inference. *Journal of the Royal Statistical Society* 1935; 98(1):39–82. [doi:10.2307/2342435](https://doi.org/10.2307/2342435)
* **Fisher's exact test for r × c tables.** Freeman GH, Halton JH. Note on an exact treatment of contingency, goodness of fit and other problems of significance. *Biometrika* 1951; 38(1–2):141–149. [doi:10.1093/biomet/38.1-2.141](https://doi.org/10.1093/biomet/38.1-2.141) · PMID 14848119
* **FDR control.** Benjamini Y, Hochberg Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 1995; 57(1):289–300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
* **Monte Carlo permutation p = (1 + b)/(B + 1).** Phipson B, Smyth GK. Permutation P-values Should Never Be Zero: Calculating Exact P-values When Permutations Are Randomly Drawn. *Statistical Applications in Genetics and Molecular Biology* 2010; 9(1):Article 39. [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585) · PMID 21044043

## Independent checks

* **mclust (check of mixture thresholds).** Scrucca L, Fop M, Murphy TB, Raftery AE. mclust 5: Clustering, Classification and Density Estimation Using Gaussian Finite Mixture Models. *The R Journal* 2016; 8(1):289–317. [doi:10.32614/rj-2016-021](https://doi.org/10.32614/rj-2016-021) · PMID 27818791
* **mclust, citation recommended by the package.** Scrucca L, Fraley C, Murphy TB, Raftery AE. Model-Based Clustering, Classification, and Density Estimation Using mclust in R. *Chapman and Hall/CRC* 2023. [doi:10.1201/9781003277965](https://doi.org/10.1201/9781003277965)

## Software

* **NumPy.** Harris CR, Millman KJ, van der Walt SJ, Gommers R, Virtanen P, Cournapeau D, et al. Array programming with NumPy. *Nature* 2020; 585(7825):357–362. [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2) · PMID 32939066
* **SciPy.** Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 2020; 17(3):261–272. [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2) · PMID 32015543
* **pandas.** McKinney W. Data Structures for Statistical Computing in Python. *Proceedings of the 9th Python in Science Conference* 2010; 56–61. [doi:10.25080/majora-92bf1922-00a](https://doi.org/10.25080/majora-92bf1922-00a)
* **Matplotlib.** Hunter JD. Matplotlib: A 2D Graphics Environment. *Computing in Science & Engineering* 2007; 9(3):90–95. [doi:10.1109/mcse.2007.55](https://doi.org/10.1109/mcse.2007.55)
* **Bioconductor.** Huber W, Carey VJ, Gentleman R, Anders S, Carlson M, Carvalho BS, et al. Orchestrating high-throughput genomic analysis with Bioconductor. *Nature Methods* 2015; 12(2):115–121. [doi:10.1038/nmeth.3252](https://doi.org/10.1038/nmeth.3252) · PMID 25633503
* **scikit-learn.** Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research* 2011; 12(85):2825–2830. <https://jmlr.org/papers/v12/pedregosa11a.html>
