# 方法与API来源

这些来源支持模型和调用方式，不验证本软件候选或本软件的具体数值。交付时外部结构引擎未成功安装；真实接口测试须在安装后的环境运行。

1. ViennaRNA RNAcofold：同材料单体/二聚体MFE、PF、平衡和概率。
   https://www.tbi.univie.ac.at/RNA/usage/man/RNAcofold.html
2. ViennaRNA全局partition function：pf_dimer、F0AB/FAB/FcAB/FA/FB定义。
   https://viennarna.readthedocs.io/en/latest/partfunc/global.html
3. ViennaRNA Python API。
   https://viennarna.readthedocs.io/en/latest/api_python.html
4. ViennaRNA安装版本与发布轮子（本包推荐2.7.2系列）。
   https://pypi.org/project/ViennaRNA/2.7.2/
5. NUPACK4.1物理模型、材料及盐范围。
   https://docs.nupack.org/4.1/model/
6. NUPACK4.1 tube_analysis、mixed material prefixes、集合/概率/浓度。
   https://docs.nupack.org/4.1/analysis/
7. NUPACK数学定义及标准态。
   https://docs.nupack.org/4.1/definitions/
8. Biopython PairwiseAligner（序列评分不作为自由能）。
   https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html
9. NEB LbaCas12a guide设计（handle、spacer和PAM方向）。
   https://www.neb.com/en-us/faqs/how-do-i-design-a-guide-rna-for-use-with-engen-lba-cas12a
10. AsCas12a direct repeat原始研究方法。
    https://pmc.ncbi.nlm.nih.gov/articles/PMC12044220/
11. Tolo AacCas12b 32116官方sgRNA/PAM说明。
    https://www.tolobio.com/product_details/32116_AacCas12b_(C2c1)_Nuclease.html
12. LwaCas13a guide原始研究方法。
    https://pmc.ncbi.nlm.nih.gov/articles/PMC11281484/
13. Independent control of thermodynamic and kinetic properties of aptamer switches。
    https://pmc.ncbi.nlm.nih.gov/articles/PMC6838323/

非假结结构、参数化环模型、有限物种平衡都是模型假设；本程序没有以引用代替数值/实验验证。第三方库遵循各自许可证，本包不包含NUPACK许可软件、外部字体或平台二进制。

0.7.1 Vienna energy-field semantics: https://viennarna.readthedocs.io/en/latest/partfunc/global.html (FA, FB, FAB, FcAB, F0AB). Flat/nested wrapper layouts are compatibility paths with independent numerical checks, not a claim about any specific installed Windows wheel.

RC3 public example provenance:
- ATP 27-nt sequence: DOI 10.1038/s41598-017-06858-w; assumed ligand Kd 6 uM from literature context in DOI 10.1038/s41467-023-38105-4. Neither establishes the exact hypothetical conditions used here.
- OTA: DOI 10.3390/ijms23094876, Tables 1–2.
- Thrombin: DOI 10.1093/nar/gkw1357, Table 1.
- Synthetic software fixtures: Python random.Random(314159), base alphabet ACGT, 42 draws then 5 draws (5' tail); no biological activity is claimed.
