# -*- coding: utf-8 -*-
"""
Plan C manuscript builder (guardrails-first).
Three guardrails as the backbone; audit compressed to motivation; closed-loop added.
Vancouver numbered references (auto-mapped by first appearance); Times New Roman.
"""
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

BLACK = RGBColor(0x00, 0x00, 0x00)
FONT = "Times New Roman"

GUARD_FIG = r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\methods_paper\figures_v0.3"
PLANC_FIG = r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-12_PlanC_Guardrails_First\figures"

# ---- reference list, ordered by first appearance in text ----
REFS = [
 ("barbie2009", "Barbie DA, Tamayo P, Boehm JS, Kim SY, Moody SE, Dunn IF, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature. 2009;462:108-112. doi:10.1038/nature08460."),
 ("hanzelmann2013", "Hanzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics. 2013;14:7. doi:10.1186/1471-2105-14-7."),
 ("love2014", "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. doi:10.1186/s13059-014-0550-8."),
 ("zhou2020", "Zhou N, Bao J. FerrDb: a manually curated resource for regulators and markers of ferroptosis and ferroptosis-disease associations. Database (Oxford). 2020;2020:baaa021. doi:10.1093/database/baaa021."),
 ("lamb2006", "Lamb J, Crawford ED, Peck D, Modell JW, Blat IC, Wrobel MJ, et al. The Connectivity Map: using gene-expression signatures to connect small molecules, genes, and disease. Science. 2006;313:1929-1935. doi:10.1126/science.1132939."),
 ("subramanian2017", "Subramanian A, Narayan R, Corsello SM, Peck DD, Natoli TE, Lu X, et al. A next generation connectivity map: L1000 platform and the first 1,000,000 profiles. Cell. 2017;171:1437-1452.e17. doi:10.1016/j.cell.2017.10.049."),
 ("yoshihara2013", "Yoshihara K, Shahmoradgoli M, Martinez E, Vegesna R, Kim H, Torres-Garcia W, et al. Inferring tumour purity and stromal and immune cell admixture from expression data. Nat Commun. 2013;4:2612. doi:10.1038/ncomms3612."),
 ("newman2015", "Newman AM, Liu CL, Green MR, Gentles AJ, Feng W, Xu Y, et al. Robust enumeration of cell subsets from tissue expression profiles. Nat Methods. 2015;12:453-457. doi:10.1038/nmeth.3337."),
 ("gelman2013", "Gelman A, Loken E. The garden of forking paths: why multiple comparisons can be a problem, even when there is no fishing expedition or p-hacking and the research hypothesis was posited ahead of time. New York: Columbia University; 2013."),
 ("marschallinger2020", "Marschallinger J, Iram T, Zardeneta M, Lee SE, Lehallier B, Haney MS, et al. Lipid-droplet-accumulating microglia represent a dysfunctional and proinflammatory state in the aging brain. Nat Neurosci. 2020;23:194-208. doi:10.1038/s41593-019-0566-1."),
 ("scheffer2017", "Scheffer IE, Berkovic S, Capovilla G, Connolly MB, French M, Guilhoto L, et al. ILAE classification of the epilepsies: Position paper of the ILAE Commission for Classification and Terminology. Epilepsia. 2017;58:512-521. doi:10.1111/epi.13709."),
 ("edgar2002", "Edgar R, Domrachev M, Lash AE. Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. Nucleic Acids Res. 2002;30:207-210. doi:10.1093/nar/30.1.207."),
 ("barrett2013", "Barrett T, Wilhite SE, Ledoux P, Evangelista C, Kim IF, Tomashevsky M, et al. NCBI GEO: archive for functional genomics data sets-update. Nucleic Acids Res. 2013;41:D991-D995. doi:10.1093/nar/gks1193."),
 ("bullard2010", "Bullard JH, Purdom E, Hansen KD, Dudoit S. Evaluation of statistical methods for normalization and differential expression in mRNA-Seq experiments. BMC Bioinformatics. 2010;11:94. doi:10.1186/1471-2105-11-94."),
 ("soneson2013", "Soneson C, Delorenzi M. A comparison of methods for differential expression analysis of RNA-seq data. BMC Bioinformatics. 2013;14:91. doi:10.1186/1471-2105-14-91."),
 ("rapaport2013", "Rapaport F, Khanin R, Liang Y, Pirun M, Krek A, Zumbo P, et al. Comprehensive evaluation of differential expression gene analysis methods for RNA-seq data. Genome Biol. 2013;14:R95. doi:10.1186/gb-2013-14-9-r95."),
 ("schurch2016", "Schurch NJ, Schofield P, Gierlinski M, Cole C, Sherstnev A, Singh V, et al. How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? RNA. 2016;22:839-851. doi:10.1261/rna.053959.115."),
 ("shi2006", "Shi L, Reid LH, Jones WD, Shippy R, Warrington JA, Baker SC, et al. The MicroArray Quality Control (MAQC) project shows inter- and intraplatform reproducibility of gene expression measurements. Nat Biotechnol. 2006;24:1151-1161. doi:10.1038/nbt1239."),
 ("irizarry2005", "Irizarry RA, Warren D, Spencer F, Kim IF, Biswal S, Frank BC, et al. Multiple-laboratory comparison of microarray platforms. Nat Methods. 2005;2:345-350. doi:10.1038/nmeth756."),
 ("shi2010", "Shi L, Campbell G, Jones WD, Campagne F, Wen Z, Walker SJ, et al. The MicroArray Quality Control (MAQC)-II study of common practices for the development and validation of microarray-based predictive models. Nat Biotechnol. 2010;28:827-838. doi:10.1038/nbt.1665."),
 ("cai2010", "Cai C, Langfelder P, Fuller TF, Oldham MC, Luo R, van den Berg LH, et al. Is human blood a good surrogate for brain tissue in transcriptional studies? BMC Genomics. 2010;11:589. doi:10.1186/1471-2164-11-589."),
 ("sullivan2006", "Sullivan PF, Fan C, Perou CM. Evaluating the comparability of gene expression in blood and brain. Am J Med Genet B Neuropsychiatr Genet. 2006;141B:261-268. doi:10.1002/ajmg.b.30272."),
 ("peng2011", "Peng RD. Reproducible research in computational science. Science. 2011;334:1226-1227. doi:10.1126/science.1213847."),
 ("sandve2013", "Sandve GK, Nekrutenko A, Taylor J, Hovig E. Ten simple rules for reproducible computational research. PLoS Comput Biol. 2013;9:e1003285. doi:10.1371/journal.pcbi.1003285."),
 ("page2021", "Page MJ, McKenzie JE, Bossuyt PM, Boutron I, Hoffmann TC, Mulrow CD, et al. The PRISMA 2020 statement: an updated guideline for reporting systematic reviews. BMJ. 2021;372:n71. doi:10.1136/bmj.n71."),
 ("ritchie2015", "Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47. doi:10.1093/nar/gkv007."),
 ("smyth2004", "Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article3. doi:10.2202/1544-6115.1027."),
 ("robinson2010", "Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139-140. doi:10.1093/bioinformatics/btp616."),
 ("benjamini1995", "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57:289-300."),
 ("holm1976", "Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1976;6:65-70."),
 ("rcore2025", "R Core Team. R: a language and environment for statistical computing. Vienna: R Foundation for Statistical Computing; 2025."),
 ("gentleman2004", "Gentleman RC, Carey VJ, Bates DM, Bolstad B, Dettling M, Dudoit S, et al. Bioconductor: open software development for computational biology and bioinformatics. Genome Biol. 2004;5:R80. doi:10.1186/gb-2004-5-10-r80."),
 ("huber2015", "Huber W, Carey VJ, Gentleman R, Anders S, Carlson M, Carvalho BS, et al. Orchestrating high-throughput genomic analysis with Bioconductor. Nat Methods. 2015;12:115-121. doi:10.1038/nmeth.3252."),
 ("yang2024", "Yang M, Li Y, Liu X, Zou S, Lei L, Zou Q, et al. Autophagy-related genes in mesial temporal lobe epilepsy: an integrated bioinformatics analysis. Acta Epileptol. 2024;6:16. doi:10.1186/s42494-024-00160-9."),
 ("sun2024", "Sun Y, Ji H, Xu L, Gu R, Striano P, Winston GP, et al. Screening for biomarkers of tuberous sclerosis complex-associated epilepsy: a bioinformatics analysis. Transl Pediatr. 2024;13:1190-1200. doi:10.21037/tp-24-211."),
 ("zhang2025", "Zhang Y, Wu Y, Du J, Chen J, Yu H, Yang K, et al. Revealing the molecular mechanisms of levofloxacin-induced cognitive impairment and epilepsy: an integrated bioinformatics and molecular dynamics simulation. BMC Pharmacol Toxicol. 2025;26:199. doi:10.1186/s40360-025-01025-8."),
 ("niesen2013", "Niesen CE, Xu J, Fan X, Li X, Wheeler CJ, Mamelak AN, et al. Transcriptomic profiling of human peritumoral neocortex tissues revealed genes possibly involved in tumor-induced epilepsy. PLoS One. 2013;8:e56077. doi:10.1371/journal.pone.0056077."),
 ("boer2010", "Boer K, Crino PB, Gorter JA, Nellist M, Jansen FE, Spliet WG, et al. Gene expression analysis of tuberous sclerosis complex cortical tubers reveals increased expression of adhesion and inflammatory factors. Brain Pathol. 2010;20:704-719. doi:10.1111/j.1750-3639.2009.00341.x."),
 ("luo2021", "Luo X, Xiang T, Huang H, Ye L, Huang Y, Wu Y. Identification of significant immune-related genes for epilepsy via bioinformatics analysis. Ann Transl Med. 2021;9:1161. doi:10.21037/atm-21-2792."),
 ("wangw2022", "Wang W, Zhang Y, Yang Y, Gu L. Network pharmacology and molecular docking to explore the mechanism of Kangxian Decoction for epilepsy. Evid Based Complement Alternat Med. 2022;2022:3333878. doi:10.1155/2022/3333878."),
 ("chensa2023", "Chen S, Jin X, He T, Zhang M, Xu H. Identification of ferroptosis-related genes in acute phase of temporal lobe epilepsy based on bioinformatic analysis. BMC Genomics. 2023;24:675. doi:10.1186/s12864-023-09782-8."),
 ("weiliang2024", "Weiliang W, Yinghao R, Weiliang H, Xiaobin Z, Chenglong Y, Weimiao A, et al. Identification of hub genes significantly linked to tuberous sclerosis related-epilepsy and lipid metabolism via bioinformatics analysis. Front Neurol. 2024;15:1354062. doi:10.3389/fneur.2024.1354062."),
 ("ren2026", "Ren J, Wang F, Li Z, Liang Z, Liu S. Amino acid- and lipid-related metabolic remodeling in PTZ-kindled mice reveals candidate plasma signatures of chronic epilepsy. Front Neurosci. 2026;20:1889410. doi:10.3389/fnins.2026.1889410."),
 ("kuang2025", "Kuang H, Meng Y, Qin X, Qian K, Gong C, Li S, et al. The role of HIF-1alpha/BNIP3 pathway in hippocampal neuronal autophagy in epilepsy. Mol Neurobiol. 2025;63:232. doi:10.1007/s12035-025-05406-2."),
 ("lis2025", "Li S, Sun L, Huang H, Wei X, Lu Y, Qian K, et al. Identifying disulfidptosis-related biomarkers in epilepsy based on integrated bioinformatics and experimental analyses. Neurobiol Dis. 2025;205:106789. doi:10.1016/j.nbd.2025.106789."),
 ("rawat2020", "Rawat C, Kushwaha S, Srivastava AK, Kukreti R. Peripheral blood gene expression signatures associated with epilepsy and its etiologic classification. Genomics. 2020;112:218-224. doi:10.1016/j.ygeno.2019.01.017."),
 ("pitkanen2011", "Pitkanen A, Lukasiuk K. Mechanisms of epileptogenesis and potential treatment targets. Lancet Neurol. 2011;10:173-186. doi:10.1016/S1474-4422(10)70310-0."),
 ("aibar2017", "Aibar S, Gonzalez-Blas CB, Moerman T, Huynh-Thu VA, Imrichova H, Hulselmans G, et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017;14:1083-1086. doi:10.1038/nmeth.4463."),
 ("foroutan2018", "Foroutan M, Bhuva DD, Lyu R, Horan K, Cursons J, Davis MJ. Single sample scoring of molecular phenotypes. BMC Bioinformatics. 2018;19:404. doi:10.1186/s12859-018-2435-4."),
 ("wilson1927", "Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22:209-212. doi:10.1080/01621459.1927.10502953."),
 ("kjaer2019", "Kjaer C, Barzaghi G, Bak LK, Goetze JP, Yde CW, Woldbye D, et al. Transcriptome analysis in patients with temporal lobe epilepsy. Brain. 2019;142:e55. doi:10.1093/brain/awz265."),
 ("johnson2015", "Johnson MR, Behmoaras J, Bottolo L, Krishnan ML, Pernhorst K, Meza Santoscoy PL, et al. Systems genetics identifies Sestrin 3 as a regulator of a proconvulsant gene network in human epileptic hippocampus. Nat Commun. 2015;6:6031. doi:10.1038/ncomms7031."),
 ("chenzp2023", "Chen ZP, Wang S, Zhao X, Fang W, Wang Z, Ye H, et al. Lipid-accumulated reactive astrocytes promote disease progression in epilepsy. Nat Neurosci. 2023;26:542-554. doi:10.1038/s41593-023-01288-6."),
 ("kegg2026", "KEGG: Kyoto Encyclopedia of Genes and Genomes. Apoptosis - Homo sapiens (human), pathway hsa04210. 2026. Available from: https://www.kegg.jp/entry/hsa04210."),
 ("murray2014", "Murray PJ, Allen JE, Biswas SK, Fisher EA, Gilroy DW, Goerdt S, et al. Macrophage activation and polarization: nomenclature and experimental guidelines. Immunity. 2014;41:14-20. doi:10.1016/j.immuni.2014.06.008."),
 ("siew2024", "Siew JJ, Chen HM, Chiu FL, Lee CW, Chang YM, Chen HL, et al. Galectin-3 aggravates microglial activation and tau transmission in tauopathy. J Clin Invest. 2024;134:e165523. doi:10.1172/JCI165523."),
 ("ortizromero2021", "Ortiz-Romero P, Gonzalez-Simon A, Egea G, Perez-Jurado LA, Campuzano V. Co-treatment with verapamil and curcumin attenuates the behavioral alterations observed in Williams-Beuren syndrome mice by regulation of MAPK pathway and microglia overexpression. Front Pharmacol. 2021;12:670785. doi:10.3389/fphar.2021.670785."),
 ("tabel2022", "Tabel M, Wolf A, Szczepan M, Xu H, Jagle H, Moehle C, et al. Genetic targeting or pharmacological inhibition of galectin-3 dampens microglia reactivity and delays retinal degeneration. J Neuroinflammation. 2022;19:229. doi:10.1186/s12974-022-02589-6."),
 ("krawczyk2022", "Krawczyk MC, Haney JR, Pan L, Caneda C, Khankan RR, Reyes SD, et al. Human astrocytes exhibit tumor microenvironment-, age-, and sex-related transcriptomic signatures. J Neurosci. 2022;42:1587-1603. doi:10.1523/JNEUROSCI.0407-21.2021."),
 ("wangzb2022", "Wang ZB, Qu J, Yang ZY, Liu DY, Jiang SL, Zhang Y, et al. Integrated analysis of expression profile and potential pathogenic mechanism of temporal lobe epilepsy with hippocampal sclerosis. Front Neurosci. 2022;16:892022. doi:10.3389/fnins.2022.892022."),
 ("ncbi2026", "National Center for Biotechnology Information. Gene Expression Omnibus: GSE272142 [data set]. 2026. Available from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272142."),
 ("gomesduarte2022", "Gomes-Duarte A, Veno MT, de Wit M, Senthilkumar K, Broekhoven MH, van den Herik J, et al. Expression of Circ_Satb1 is decreased in mesial temporal lobe epilepsy and regulates dendritic spine morphology. Front Mol Neurosci. 2022;15:832133. doi:10.3389/fnmol.2022.832133."),
]
NUM = {k: i + 1 for i, (k, _) in enumerate(REFS)}


def cite(*keys):
    return "[" + ",".join(str(NUM[k]) for k in keys) + "]"


doc = Document()
sec = doc.sections[0]
sec.page_width = Cm(21.0)
sec.page_height = Cm(29.7)
sec.top_margin = sec.bottom_margin = Cm(2.5)
sec.left_margin = sec.right_margin = Cm(2.5)


def _set_font(run, size=12, bold=False, italic=False, color=BLACK):
    run.font.name = FONT
    run._element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color


def force_style_font(style):
    rpr = style.element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.insert(0, rfonts)
    for attr in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme",
                 "w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
        rfonts.attrib.pop(qn(attr), None)
    for slot in ("w:ascii", "w:hAnsi", "w:eastAsia", "w:cs"):
        rfonts.set(qn(slot), FONT)


normal = doc.styles["Normal"]
force_style_font(normal)
normal.font.size = Pt(12)
normal.font.color.rgb = BLACK
npf = normal.paragraph_format
npf.line_spacing = 1.5
npf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
npf.space_before = Pt(0)
npf.space_after = Pt(0)


def style_heading(name, size):
    st = doc.styles[name]
    force_style_font(st)
    st.font.size = Pt(size)
    st.font.bold = True
    st.font.color.rgb = BLACK
    pf = st.paragraph_format
    pf.space_before = Pt(12)
    pf.space_after = Pt(6)
    pf.line_spacing = 1.15
    pf.keep_with_next = True


style_heading("Heading 1", 15)
style_heading("Heading 2", 13)
style_heading("Heading 3", 12)


def h1(text):
    return doc.add_paragraph(text, style="Heading 1")


def h2(text):
    return doc.add_paragraph(text, style="Heading 2")


def body(text):
    p = doc.add_paragraph()
    r = p.add_run(text)
    _set_font(r, 12)
    p.paragraph_format.space_after = Pt(6)
    return p


# ================= TITLE =================
t = doc.add_paragraph()
tr = t.add_run("Guardrails for transcriptome re-analysis: three calibrated safeguards for "
               "pathway direction, perturbation reversal and sample contamination, motivated "
               "by an audit of 150 epilepsy differential-expression pipelines")
_set_font(tr, 16, bold=True)
t.alignment = WD_ALIGN_PARAGRAPH.CENTER
t.paragraph_format.space_after = Pt(14)

for line in [
    "Zhenglin Liu1, Jian Yin1,2,*",
    "1 Department of Neurosurgery, The Second Affiliated Hospital of Dalian Medical University, "
    "467 Zhongshan Road, Shahekou District, Dalian 116023, Liaoning, China",
    "2 Shenzhen Hospital of Southern Medical University, Shenzhen, Guangdong, China",
    "*Corresponding author: Jian Yin, MD. Email: jyin@dmu.edu.cn; ORCID: 0000-0002-5167-9821",
]:
    p = doc.add_paragraph()
    r = p.add_run(line)
    _set_font(r, 11)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.space_after = Pt(4)

# ================= ABSTRACT =================
h1("Abstract")
body("Secondary analysis of public transcriptomes can yield plausible but misleading results without "
     "any software error. We first use a method-of-methods audit of epilepsy transcriptomics to "
     "establish that these silent failures occur in real published workflows, then develop and "
     "validate three guardrails against the failure modes they expose: direction-resolved pathway "
     "scoring, a shared-reference Monte Carlo test for perturbation reversal, and a fixed-rule "
     "contamination gate with sample-unit auditing.")
body("Only 3 of 65 audited articles (4.6%) provided both a usable threshold and a complete gene list, "
     "and 81 of 150 controlled pipelines (54.0%) had zero overlap with platform-testable published "
     "genes; the median Jaccard index among nonzero comparisons was 0.0297. Across five scenarios "
     "comprising 13,500 simulated datasets, merged z and ssGSEA scores called significant activation "
     "in 55.7% and 54.7% of 2,700 suppressor-only datasets, whereas arm-resolved z scoring yielded "
     "0.04%. Under concordant up-regulation, any-direction false-positive rates were 4.26% for net z, "
     "8.48% for net singscore and 46.85% for net AUCell. At shared-reference correlation rho = 0.5, "
     "the Monte Carlo test rejected 5.1% of null evaluations versus 100.0% for the binomial and naive "
     "sign-permutation tests; underestimating rho by 0.1 raised rejection to 58.3-63.4%. After "
     "duplicate exclusion and grouped nested cross-validation, cross-validated AUCs were 0.717 and "
     "0.725 for pre-gate and post-gate panels. Applying the guardrails to the audited GSE32534 "
     "dataset reproduced the direction ambiguity in 20 of 25 pipelines, closing the problem-to-solution "
     "loop. The guardrails improve direction reporting, sensitivity analysis and sample-unit auditing, "
     "but cannot replace appropriate study design.")
p = doc.add_paragraph()
r = p.add_run("Keywords: transcriptome re-analysis; pipeline audit; pathway scoring; perturbation "
              "reversal; Monte Carlo null; biomarker confounding; reproducibility")
_set_font(r, 11, italic=True)
p.paragraph_format.space_before = Pt(8)

# ================= 1 INTRODUCTION =================
h1("1. Introduction")
body("Much of current molecular medicine rests on secondary analysis: public expression datasets are "
     "re-scored, re-classified and re-mined to support mechanistic and biomarker claims. The component "
     "tools - pathway enrichment scoring " + cite("barbie2009", "hanzelmann2013") +
     ", differential-expression contrasts " + cite("love2014") + " and machine-learned signatures - "
     "have been benchmarked extensively as individual methods. What happens between tools has received "
     "less scrutiny. Analysts make reasonable-looking choices that can alter a conclusion without "
     "producing a warning: the software runs, the p-values look small, and the problem becomes visible "
     "only when the result is re-derived from first principles.")
body("Benchmarking individual algorithms cannot show how often these between-tool failures occur in "
     "real published workflows. A case-control gene list is conditional on the sampled tissue, clinical "
     "contrast, platform, preprocessing, statistical model and reporting choices, and a list derived "
     "from whole blood does not estimate the same biological quantity as one from resected hippocampus, "
     "even when both are labelled epilepsy genes. We therefore begin with an empirical audit that treats "
     "the complete analysis pipeline as the unit of evaluation. This audit frames the magnitude of the "
     "problem and motivates the three procedures that form the contribution of this paper.")
body("The first failure mode concerns pathway activity scoring. Curated gene sets can mix genes with "
     "opposing regulatory directions. FerrDb, for example, annotates ferroptosis driver and suppressor "
     "genes explicitly " + cite("zhou2020") + ". Combining both annotations into one gene set discards "
     "this information. When regulation is concentrated in one arm, a merged score averages activation "
     "and resistance into a single number whose sign need not describe either arm. Subtracting arm "
     "scores is a possible remedy, but rank-based scoring engines need not have identical null behaviour.")
body("The second concerns perturbation reversal rates. A common rescue analysis computes a disease "
     "contrast and a treatment contrast, then reports the fraction of disease-altered genes whose "
     "direction the perturbation reverses " + cite("lamb2006", "subramanian2017") + ". Because "
     "untreated disease samples enter both contrasts, the fold-change estimates are correlated by "
     "construction. A reversal percentage without a test, or a test based on independent gene-level "
     "signs, ignores this correlation.")
body("The third concerns tissue biomarkers. Bulk signatures learned from case-control comparisons can "
     "recapitulate cell-composition differences rather than within-cell disease biology "
     + cite("yoshihara2013", "newman2015") + ". Exclusion rules devised after the results are known do "
     "not control this risk " + cite("gelman2013") + ". A further problem is pseudoreplication when "
     "cells rather than donors are treated as independent observations.")
body("For each problem we quantify conventional practice in controlled simulations, examine real "
     "datasets and state the conditions under which a proposed guardrail fails. The three procedures are "
     "direction-resolved pathway scoring, a shared-reference Monte Carlo null for reversal rates, and a "
     "fixed-rule contamination gate with sample-unit auditing. Worked examples come from an analysis of "
     "lipid-droplet-accumulating microglia (LDAM) " + cite("marschallinger2020") + " in temporal lobe "
     "epilepsy; they illustrate the methods and do not independently validate the underlying biology.")

# ================= 2 METHODS =================
h1("2. Methods")
h2("2.1 Overview")
body("Each guardrail is specified by the failure mode it addresses, the procedure and its evaluation. "
     "Evaluations combine synthetic data with known ground truth and public datasets. The independent "
     "reruns used master seeds 20261204 for scoring, 20261205 for reversal-rate benchmarks, 20261206 "
     "for biomarker analyses and 20261207 for the external reversal dataset. Legacy seed-42 outputs "
     "were used only for numerical comparison and were not mixed with the new random streams. The "
     "ssGSEA comparator is a vectorized Python implementation of the signed-max random walk (alpha = "
     "0.25, without range normalization) " + cite("barbie2009") + ", not the R/GSVA package; neither it "
     "nor the historical gsva-like score is labelled as GSVA.")

h2("2.2 Empirical audit of published pipelines")
body("Audit framework. The audit had two linked components: a reporting and extractability audit of "
     "published epilepsy transcriptomic articles, and an independent reanalysis of public expression "
     "matrices. Epilepsy comprises heterogeneous syndromes differing in cause, substrate and treatment "
     + cite("scheffer2017", "pitkanen2011") + ". PubMed was searched on 7 December 2026 for English "
     "records dated January 2019 through November 2026, combining epilepsy, transcriptomic and GEO "
     "accession terms; after deduplication, 65 unique articles entered the reporting audit, and the "
     "literature-identification step followed applicable PRISMA 2020 items " + cite("page2021") + ". "
     "For each article the audit captured tissue, clinical contrast, platform, differential-expression "
     "method, significance and fold-change thresholds, and whether a complete gene list was "
     "extractable. GEO series matrices and platform annotations were inspected independently of the "
     "article claims " + cite("edgar2002", "barrett2013") + ".")
body("Controlled 150-pipeline experiment. Three GEO datasets and five clinical contrasts were "
     "reanalysed with three engines, two significance rules and five absolute log2 fold-change "
     "thresholds, giving 5 x 3 x 2 x 5 = 150 pipelines. Limma was applied to log2 microarray "
     "intensities " + cite("ritchie2015", "smyth2004") + "; for deliberate misuse arms, intensities "
     "were exponentiated and rounded before supplying to count models "
     + cite("love2014", "robinson2010") + ", a recurrent error that is not recommended. The two "
     "significance rules were unadjusted P < 0.05 and Benjamini-Hochberg FDR < 0.05 "
     + cite("benjamini1995") + ", with Holm adjustment as a sensitivity check " + cite("holm1976") +
     ". List agreement was measured by the Jaccard index, and 2,000 same-size random lists per "
     "non-empty pipeline supplied a list-size null. Small-sample uncertainty was examined in "
     "GSE32534 by 25 exhaustive leave-one-out four-versus-four subsets. Analyses used R 4.4.3 and the "
     "Bioconductor ecosystem " + cite("rcore2025", "gentleman2004", "huber2015") + ". Differential-"
     "expression methods are known to differ in error control and power, especially at small sample "
     "sizes " + cite("bullard2010", "soneson2013", "rapaport2013", "schurch2016") + ", and "
     "peripheral blood is not a molecular duplicate of brain tissue "
     + cite("cai2010", "sullivan2006") + "; the MAQC studies likewise establish that platform and "
     "preprocessing alter conclusions " + cite("shi2006", "irizarry2005", "shi2010") + ". Only "
     "articles providing both a threshold and a complete list were eligible for list comparison; a "
     "threshold without the list was classified as not assessable rather than as a failed reproduction.")
body("Dataset provenance and eligible lists. The reanalysed datasets were treated as distinct, non-"
     "interchangeable objects rather than as interchangeable epilepsy evidence. GSE32534 comprises five "
     "epilepsy and five non-epilepsy FFPE peritumoral neocortical samples, with both groups drawn from "
     "patients with low-grade brain tumours " + cite("niesen2013") + ", whereas GSE16969 contains six "
     "tuberous sclerosis cortical-lesion samples and three autopsy controls "
     + cite("boer2010") + "; GSE143272 supplies peripheral blood from 50 controls, 34 drug-naive "
     "patients and 57 treated patients " + cite("rawat2020") + ". Only three articles met the dual "
     "threshold-and-list requirement and contributed complete extractable lists "
     + cite("yang2024", "sun2024", "zhang2025") + ", which were the sole units eligible for list "
     "comparison. Computational reproducibility was understood as the ability to reconstruct data "
     "provenance, executable decisions and accessible outputs, not merely agreement of a selected "
     "summary " + cite("peng2011", "sandve2013") + ". Any missing threshold or list was recorded as "
     "non-assessable and never imputed.")

h2("2.3 Direction-resolved pathway scoring")
body("Failure mode and procedure. For a pathway with oppositely acting arms, a merged score is a "
     "monotone aggregate of all member genes. Arm scores are calculated separately and the net score "
     "is S_net = S_driver - S_suppressor. Direction calls use S_net, with both arm scores retained for "
     "inspection. Five implementations were compared: merged z, merged ssGSEA, arm-net z, arm-net "
     "singscore and arm-net AUCell "
     + cite("barbie2009", "aibar2017", "foroutan2018") + ".")
body("Simulation benchmark. Each dataset contained 2,000 genes including a 250-gene pathway. Driver "
     "fractions were 0.9, 0.7 or 0.5; effect sizes 0.2, 0.5 or 1.0 SD; sample sizes 10, 50 or 200 per "
     "group; every combination was repeated 100 times across five stages: suppressor-only up, "
     "driver-only up, opposing-arm regulation, concordant up-regulation of both arms, and "
     "suppressor-only up with independent genes. Thus 13,500 datasets and 67,500 method-level results "
     "were generated. For a non-zero estimand, direction error meant a case-control score difference "
     "that was zero or opposite to the expected sign; significant wrong-direction calls additionally "
     "required two-sided Welch P < 0.05. For concordant up-regulation the net estimand was zero, so "
     "net methods were evaluated by any-direction false positives. Rates carry Wilson 95% intervals "
     + cite("wilson1927") + ". Singscore used ascending minimum ranks with centring before "
     "subtraction; AUCell used the top 100 of 2,000 genes per arm. These were Python implementations; "
     "no R/Bioconductor run is claimed.")
body("Real-data criterion. A merged-significant but net-reversed event required a merged association "
     "with the biological variable at P < 0.05 and opposite signs for the merged and net associations; "
     "net significance was not required. The criterion was applied to GSE134697, GSE63808 and "
     "GSE190452 at cell and donor levels "
     + cite("kjaer2019", "johnson2015", "chenzp2023") + ". Non-ferroptosis extensions used apoptosis "
     "hand-curated into pro- and anti-apoptotic arms " + cite("kegg2026") + " and simplified M1/M2 "
     "operational panels " + cite("murray2014") + ".")
body("Directional gene sets and implementation checks. The opposing-arm analyses used curated, "
     "direction-resolved sets rather than ad hoc partitions. The apoptosis panel contained 15 "
     "pro-apoptotic genes and 10 anti-apoptotic genes, of which nine were detected in GSE32534; a "
     "ten-gene microglial marker panel used for the composition axis was detected in full. Where a "
     "curated resource did not encode direction, genes were partitioned from the documented pathway "
     "biology and the partition was frozen before any scoring. Singscore used ascending minimum ranks, "
     "theoretical-bound normalization and per-arm centring before subtraction, and fixed tests "
     "containing ties agreed exactly with an independent implementation; AUCell used the top 100 of "
     "2,000 genes per arm and its low-level calculation agreed exactly with a reference run. These "
     "checks establish implementation agreement on fixed inputs rather than universal statistical "
     "validity, and no R/Bioconductor execution is claimed for the Python engines.")

h2("2.4 A shared-reference Monte Carlo null for reversal rates")
body("Failure mode and contrast geometry. Let A_g be the disease log2 fold change and B_g the rescue "
     "log2 fold change. Under a Gaussian approximation with common error variance and shared-reference "
     "correlation rho, the two contrasts share the untreated disease samples and Cov(error_A, error_B) "
     "= -rho sigma^2, making opposite-sign coincidences more likely than independence implies. If both "
     "contrasts use the same control, the covariance is positive and sign concordance is inflated.")
body("Test statistic and null. The statistic T is the fraction of doubly-hit genes with A_g B_g < 0. "
     "Both contrasts were filtered at |log2FC| > 0.3 and |log2FC|/sigma > 1.96. Under the null, q = 0.5 "
     "denotes no preferential direction of true reversal, not zero perturbation effect. For each "
     "evaluation 5,000 independent null datasets were generated with matched rho and filtering, and "
     "the upper-tail p-value was (1 + count of null T at least observed)/(B + 1). Comparators were an "
     "empirical >70% rule, a one-sided exact binomial test and naive random-sign permutation with 199 "
     "permutations. Calibration used 1,000 evaluations per setting across rho = 0 to 0.8; power was "
     "evaluated at rho = 0.5 and q = 0.55 to 0.90. Three additional null models (lognormal "
     "heteroscedasticity, Student t5 noise and gene-block correlation) and rho misspecification by "
     "plus/minus 0.1 were tested. Published differential-expression tables for TD139-treated human "
     "iPSC microglia and Lgals3-knockout Tau22 mice were reanalysed "
     + cite("siew2024") + ", and external portability was examined in GSE162092 and GSE211119 "
     + cite("ortizromero2021", "tabel2022") + ".")
body("Conditional analysis and external preprocessing. Exact conditional sensitivity was attempted at "
     "rho = 0.5 by retaining only null simulations whose doubly-hit count equalled the observed count, "
     "under a prespecified budget of 20,000 proposals per dataset with a target of 500 and a minimum "
     "of 100 accepted simulations; marginal and conditional analyses were kept separate. The two "
     "external portability cases used different preprocessing. GSE162092 (three samples per group) was "
     "analysed on log2 normalized counts using equal-variance t-tests, nominal P < 0.05 and a "
     "1.25-fold-change threshold. In GSE211119, two flow-cell count files per animal were summed before "
     "normalization, yielding nine animals rather than 18 biological samples; genes with at least one "
     "count per million in three animals were retained, and the Monte Carlo null matched the resulting "
     "t critical value. Both external analyses are exploratory demonstrations of workflow portability "
     "rather than independent biological confirmation, and a BH q < 0.05 sensitivity analysis was "
     "recorded alongside the nominal results.")

h2("2.5 Fixed-rule contamination gate, sample-unit auditing and retraining")
body("Failure mode and gate. Tissue case-control comparisons can differ in cell composition. "
     "Candidate genes were screened using previously fixed exclusion criteria: |rho| >= 0.5 with the "
     "microglial composite, rank-resolved association P > 0.05 after adjustment for microglial content, "
     "and DESeq2 adjusted P >= 0.05; a candidate was excluded only when all three criteria were met. "
     "The rules were not changed during the benchmark; this is not presented as prospective "
     "registration. The derivation cohort GSE168375 was reduced to 38 diagnosis-specific title-"
     "inferred analysis groups after excluding six peritumour arrays "
     + cite("krawczyk2022") + ". LASSO, SVM-RFE and random forests used five-fold five-repeat grouped "
     "outer cross-validation with four-fold grouped inner folds; scaling and feature selection were "
     "repeated within training folds. The blood model GSE143272 was reduced to 34 drug-naive cases and "
     "50 independently numbered controls after excluding follow-up arrays and a labelled replicate "
     + cite("rawat2020") + ". External evaluation applied frozen coefficients to GSE205661, "
     "GSE272142 and GSE186334 with 2,000 paired group-stratified bootstraps "
     + cite("wangzb2022", "ncbi2026", "gomesduarte2022") + ". A composition stress test regenerated "
     "donor-by-cell-class profiles from GSE190452 and generated six pseudo-bulk nuisance scenarios at "
     "microglial proportion gaps of 0 to 20 percentage points.")

h2("2.6 Closed-loop application and reproducibility")
body("To connect the audit and the guardrails on real data, the fixed B1 and B3 algorithms were "
     "applied to the audited GSE32534 dataset (n = 10), reusing the audit preprocessing and the same "
     "25 leave-one-out four-versus-four contrasts. An R bridge reproduced the audit pipeline tables "
     "and exported symbol-level expression and the 25 differential-expression tables; a Python module "
     "then computed direction-resolved and undirected scores and the contamination gate. The two "
     "language stacks communicate through exported files rather than in-process calls. All scripts "
     "regenerate every reported number from the saved tables; per-replicate outputs, sample-exclusion "
     "lists, frozen coefficients, environment specifications and run logs accompany the submission.")

# ================= 3 RESULTS =================
h1("3. Results")
h2("3.1 The audit motivates the guardrails")
body("Of 104 records, 65 unique articles entered the reporting audit (18 human-brain, 13 "
     "peripheral-blood, 14 animal, 11 mixed and 9 unresolved). Only three articles (4.6%) satisfied "
     "the dual requirement of an explicit threshold and a complete extractable list, contributing 226 "
     "entries and 222 unique symbols; the remaining 62 were not labelled irreproducible but not "
     "assessable for the list comparison. The three eligible lists had pairwise Jaccard values of "
     "0.0105, 0.0139 and 0.0054, showing that a generic epilepsy-gene label conceals different "
     "analytical objects. Six articles showed tissue labels inconsistent with GEO metadata.")
body("Independent repository verification changed the interpretation of several published analyses. "
     "Four articles described peripheral-blood datasets as brain tissue "
     + cite("luo2021", "wangw2022", "chensa2023", "yang2024") + ", while two showed the opposite "
     "direction of mislabelling " + cite("weiliang2024", "ren2026") + ". These discrepancies do not "
     "establish why the differences occurred, but they show why accession-level metadata verification "
     "is required before any cross-study biological comparison. A separate problem concerned the "
     "case-only GSE63808 accession, which contains 129 hippocampal specimens from drug-resistant "
     "temporal lobe epilepsy surgery but no non-epilepsy control arm. Two studies nevertheless used "
     "this accession in diagnostic-model evaluation " + cite("kuang2025", "lis2025") + ". A case-only "
     "dataset cannot supply a non-epilepsy denominator for a conventional diagnostic area-under-the-"
     "curve calculation, so that validation step is not assessable, even though the downstream "
     "analyses are not thereby all invalidated.")
body("Across the 150 pipelines, 81 (54.0%) had zero overlap with platform-testable published genes; "
     "among the 69 nonzero comparisons the median platform-restricted Jaccard was 0.0297 (range "
     "0.0035-0.0723). Within a contrast, method-pair Jaccard values were far higher at 0.30-0.86, "
     "while genome-wide effect-size rankings were almost identical (Spearman 0.960-1.000): high rank "
     "correlation did not survive discontinuous thresholding. In the GSE32534 leave-one-out analysis, "
     "the 25 four-versus-four subsets produced a union of 7,662 genes but only 444 (5.8%) recurred in "
     "at least 80% of subsets and 261 in all 25, with median list size 1,572 (1,213-2,987). A "
     "five-versus-five analysis can therefore generate a large nominal list while most candidates are "
     "sensitive to removing one observation per group. These findings establish that the failure modes "
     "addressed below are widespread in practice.")

h2("3.2 Direction-resolved scoring")
body("In the 2,700 suppressor-up datasets, merged z and merged ssGSEA assigned the wrong direction in "
     "2,454 (90.9%) and 2,412 (89.3%) datasets, whereas arm-net z, singscore and AUCell erred in 77 "
     "(2.9%), 80 (3.0%) and 143 (5.3%). Merged z and ssGSEA called significant activation in the "
     "wrong direction in 1,505 (55.7%) and 1,476 (54.7%) datasets; each arm-net method did so once "
     "(0.04%). At effect size 1.0 SD and n = 200, merged false activation reached 94-100% while all "
     "arm-net methods had none.")
body("The effect-size and sample-size decomposition showed that the merged-score failure was not "
     "confined to weak or noisy settings. At the largest effect (1.0 SD) and largest sample (n = 200 "
     "per group), merged z false activation reached 94%, 100% and 100% across driver fractions 0.9, "
     "0.7 and 0.5, with merged ssGSEA at 96%, 100% and 100%, whereas every arm-net method remained "
     "at zero in these high-signal settings. At smaller effects the arm-net methods retained low "
     "single-digit error while merged error stayed high, indicating that increasing sample size "
     "sharpens rather than corrects the wrong-direction merged call. The independent-seed differences "
     "from the legacy benchmark were small and were not interpreted as algorithmic improvement, because "
     "the same fixed implementations were used and only the random stream changed.")
body("When only the driver arm was up, true-positive rates ranged 79.7-85.5%; under opposing-arm "
     "regulation, net z, singscore and AUCell true positives were 92.9%, 93.3% and 89.9%. Concordant "
     "up-regulation exposed a different limit: with the true net difference equal to zero, any-"
     "direction false-positive rates were 4.26% for net z, 8.48% for net singscore and 46.85% for net "
     "AUCell. In the independent-gene suppressor-up stage, merged false activation was 88.7% and 85.6% "
     "while arm-net methods had zero. These results support arm reporting but do not justify treating "
     "different net-score engines as interchangeable.")
body("In real cohorts the operational criterion was met in two of two bulk cohorts and two of four "
     "available comparison units. In GSE134697, merged and net associations were rho = 0.912 (P = "
     "6.30e-14) and rho = -0.380 (P = 2.68e-2); in GSE63808 they were 0.601 (P = 5.15e-14) and -0.376 "
     "(P = 1.10e-5). In GSE190452 the merged associations were significant at cell and donor levels "
     "but the net association did not reverse. These counts demonstrate occurrence, not prevalence.")

h2("3.3 Shared-reference calibration")
body("At rho = 0.2, the binomial and naive permutation tests rejected the null in 98.2% and 97.7% of "
     "evaluations. At rho = 0.5 both rejected 100.0%, the >70% rule 97.7%, and the shared-reference "
     "Monte Carlo procedure 5.1% (Wilson 95% CI 3.90-6.64%); across the rho grid Monte Carlo rejection "
     "ranged 4.5-5.8%. At rho = 0.5, Monte Carlo power was 27.9%, 68.8% and 100.0% at true reversal "
     "probabilities 0.55, 0.60 and 0.70. The high rejection of the independence-based comparators "
     "cannot be read as superior power because their null rejection was already inflated.")
body("When each noise model was known and used for matched calibration, Monte Carlo type-I error was "
     "5.5% under heteroscedasticity, 5.8% under Student t5 and 4.8% under gene-block correlation. "
     "Misspecifying rho had a much larger effect: when the assumed value was 0.1 below the true value, "
     "rejection was 58.3%, 63.4% and 61.7% for true rho = 0.4, 0.5 and 0.6, whereas assuming 0.1 too "
     "high gave 0.1%. Underestimating shared-reference noise is therefore anti-conservative.")
body("In human iPSC microglia, TD139 reversed 414 of 519 doubly-hit genes (79.77%), with add-one "
     "p = 0.001996 at all three rho values; in Tau22 Lgals3-knockout mice, 346 of 407 reversed "
     "(85.01%), with p = 0.003992, 0.111776 and 0.806387 at rho = 0.4, 0.5 and 0.6. In GSE162092, 32 "
     "of 33 genes reversed (96.97%) with rho = 0.5 p = 0.223553; in GSE211119, 1,401 of 1,405 reversed "
     "(99.72%) but the observed doubly-hit count dwarfed null medians (15-20), and BH q < 0.05 gave "
     "zero hits. These are marginal, exploratory sensitivity analyses; none is conditional on the "
     "observed doubly-hit count, and sign reversal is not itself a functional endpoint.")
body("Exact conditional sampling within the declared budget did not yield reportable conditional p-"
     "values: it produced 0, 9 and 0 accepted simulations for the mouse, human and GSE162092 analyses, "
     "none reaching the minimum of 100, so no conditional p-value is reported and the marginal values "
     "above must not be interpreted as conditional on the observed doubly-hit counts. The external "
     "preprocessing differences further qualify the portability evidence. In GSE162092 the three-"
     "sample groups gave wide null medians, whereas in GSE211119 summing the two flow-cell files per "
     "animal was essential to avoid treating technical files as biological replicates; ignoring that "
     "step would have inflated the effective sample size from nine to 18. These instances establish "
     "workflow portability and filtering sensitivity, not FDR-confirmed rescue or disease specificity.")

h2("3.4 Contamination gate and sample-unit auditing")
body("After title-based aggregation in GSE168375, grouped nested cross-validation gave mean AUCs of "
     "0.619 for LASSO, 0.592 for SVM-RFE and 0.660 for random forests; the full-data selection "
     "S100A10, CD9 and SYNGR2 had an apparent AUC of 0.827 that is not an unbiased generalization "
     "estimate. Excluding the labelled replicate in GSE143272 left 34 cases and 50 controls; apparent "
     "AUCs were 0.802 and 0.799 while grouped cross-validated AUCs were 0.717 and 0.725. External "
     "AUCs for the old versus new panels were 0.907 versus 0.889, 0.833 versus 0.833 and 0.640 versus "
     "0.600, with wide bootstrap intervals that do not support non-inferiority.")
body("In the fixed-Poisson pseudo-bulk scenario, mean old-panel AUC at 0, 5, 10 and 20 percentage-"
     "point gaps was 0.507, 0.587, 0.625 and 0.675; the new panel was similar, and the gate produced "
     "only a descriptive 6.46% reduction in AUC inflation at the 20-point gap. Composition-induced "
     "discrimination persisted in all six nuisance scenarios. The gate therefore removes selected "
     "composition-associated features but does not correct composition.")
body("The blood-model and external evaluations reinforced the distinction between apparent and "
     "generalizable performance. The pre-gate seven-gene, post-gate six-gene and four-gene "
     "sensitivity panels were refitted on the same 34-versus-50 analysis set with ten-fold, ten-repeat "
     "grouped cross-validation that re-estimated scaling inside each fold, so the apparent AUCs near "
     "0.80 consistently exceeded the grouped estimates near 0.72. Frozen-coefficient external "
     "application used cohort-level gene z-scoring without refitting, and the external cohorts gave "
     "inconsistent AUCs with wide bootstrap intervals that reached chance in the smallest tissue "
     "contrast. This pattern is consistent with a weak peripheral signal and transportability of the "
     "scoring procedure rather than a validated diagnostic blood test, and it underscores why an "
     "external label alone does not establish independent validation.")

h2("3.5 Closed-loop on the audited GSE32534 data")
body("Applying the fixed B1 algorithm to the 25 audit contrasts reproduced the direction ambiguity on "
     "real data. The undirected merged score called down in all 25 pipelines (delta -0.036 to -0.427), "
     "whereas the direction-resolved arm-net score called up in 20 of 25 (the five down pipelines were "
     "p05, p10, p15, p22 and p25). The two scores therefore gave systematically opposite directions in "
     "20 of 25 pipelines (80%), extending the simulation evidence to the audited dataset. At four-"
     "versus-four, however, neither score reached significance (all Welch P > 0.05; smallest merged P = "
     "0.051), so the result demonstrates directional disagreement rather than a confirmed effect.")
body("The fixed B3 gate flagged 591 of 1,366 recurrent candidates, but 79.6% had partial-correlation "
     "P > 0.05 (median 0.187). With only ten samples the partial correlation is underpowered, so the "
     "high flag rate is driven by the power-limited criterion and must not be interpreted as a 43% "
     "contamination rate. The high-power gate evidence therefore rests on the GSE168375 analysis (n = "
     "49), where the fixed rule excluded LPCAT2 and SPP1 while retaining a cross-validated AUC of "
     "0.725, consistent with the gate acting as a conservative fixed rule rather than a composition "
     "correction.")
body("The trigger decomposition supports this interpretation. The 591 flagged candidates were not "
     "excluded primarily through the strong-correlation arm: the partial-correlation condition was the "
     "binding criterion, with a median partial P of 0.187 and 79.6% above 0.05, whereas the |rho| >= "
     "0.5 arm alone would have captured far fewer. The gate therefore behaves as designed under a "
     "fixed rule, but at n = 10 its apparent specificity is dominated by the low power of the adjusted "
     "test rather than by evidence that the flagged genes are composition-driven. This is why the "
     "GSE32534 flags are treated as a diagnostic demonstration while the adequately powered GSE168375 "
     "cohort carries the substantive gate claims.")

# ================= 4 DISCUSSION =================
h1("4. Discussion")
h2("4.1 From audit to guardrails")
body("The audit and the guardrails answer two halves of one question. The audit shows the failures are "
     "not theoretical: only 4.6% of articles supplied enough to re-derive a list, 54.0% of controlled "
     "pipelines had zero published-gene overlap, and only 5.8% of GSE32534 candidates were stable to "
     "leave-one-out removal. The guardrails then show that three pre-specified procedures change the "
     "answer in the intended direction, and the closed-loop analysis confirms that the same direction "
     "ambiguity appears when the algorithms are run on the audited data. Together they support a single "
     "conclusion: the credible output of a re-analysis is a calibrated, auditable pipeline rather than "
     "a single gene list.")
h2("4.2 Scope and limits of the three guardrails")
body("Direction-resolved scoring is relevant when a gene set mixes opposing directions and the "
     "question is directional; the concordant-arm benchmark adds that subtracting arms does not "
     "guarantee nominal error rates, particularly for AUCell. Arm scores, net scores, the engine and "
     "the estimand should be reported together. The shared-reference null applies to quantitative "
     "reversal fractions from contrasts that share samples; the rho-mismatch results are a central "
     "limitation because a sensitivity grid cannot identify the true correlation. The contamination "
     "gate removes selected composition-associated features but does not correct composition, and "
     "donor-level analysis addresses pseudoreplication rather than bulk composition. No single engine "
     "was best across every scenario.")
h2("4.3 Practical checklist")
body("Inspect arm annotations before a directional claim and report arm and net scores alongside a "
     "merged score; do not substitute one scoring engine for another without checking null behaviour "
     "under concordant and opposing regulation. Draw the contrast diagram before reporting reversal "
     "percentages, report a range of rho assumptions and treat >70% rules as uncalibrated rather than "
     "as p-values. Audit biological and technical sample units before training, remove labelled "
     "duplicates, keep donors disjoint across folds, and report nominal and multiplicity-filtered "
     "results together. Treat donor-level analysis and composition correction as different tasks, and "
     "report non-replications as prominently as positive findings.")
h2("4.4 Relation to existing methods and generalizability")
body("The three guardrails are deliberately narrow and complement rather than replace established "
     "frameworks. Direction-resolved scoring does not introduce a new enrichment estimator; it changes "
     "how an existing engine is applied when a curated set already encodes opposing directions, the "
     "same information loss that single-sample scoring was designed to make visible. The shared-"
     "reference Monte Carlo null extends permutation inference to a contrast geometry that violates "
     "the independence those tests assume, and the contamination gate operationalizes a fixed, "
     "predeclared exclusion rule rather than a new composition-correction model, which remains the "
     "task of methods that explicitly model cell fractions. Because each failure mode is a property of "
     "the analysis geometry, the procedures transfer beyond epilepsy: direction-mixed sets occur in "
     "any curated pathway with opposing regulators, shared-reference correlation arises whenever two "
     "contrasts reuse a control arm, and composition or pseudoreplication risk attends any bulk or "
     "single-cell case-control comparison. The numerical thresholds should be re-fixed for each data "
     "type, while the reusable contribution is the logic of stating the estimand, matching the null to "
     "the contrast geometry and reporting the failure boundary.")
h2("4.5 Limitations")
body("The audit is a PubMed-based English-language sample rather than an exhaustive multi-database "
     "review, and it uses microarray and small FFPE datasets, so the rates should not be extrapolated "
     "to single-cell or population-scale studies. The scoring simulations cover five controlled "
     "scenarios and do not reproduce the full covariance of tissue transcriptomes; no new GSVA "
     "benchmark was performed. The reversal model specifies rather than identifies rho, and exact "
     "conditional nulls were not estimable within the declared budget. The closed-loop GSE32534 "
     "analysis has only ten samples, so its B3 flags are power-limited and its B1 differences are not "
     "significant; the high-power gate evidence comes from GSE168375, which itself lacks a verified "
     "array-to-patient map. External biomarker cohorts contain only 5-9 samples per group. These "
     "limitations define the procedures as safeguards for analysis and reporting rather than cures for "
     "design limitations.")

# ================= 5 CONCLUSIONS =================
h1("5. Conclusions")
body("An audit of 65 articles and 150 controlled pipelines shows that silent failures in transcriptome "
     "re-analysis are widespread: complete reporting is rare, list membership is highly conditional on "
     "analytical choices, and platform and tissue constraints limit direct comparison. Three calibrated "
     "guardrails address the exposed failure modes, and a closed-loop application reproduces the "
     "direction ambiguity on the audited data. Arm-resolved scoring keeps opposing directions visible, "
     "a shared-reference Monte Carlo test gives a valid null for reversal despite correlated fold "
     "changes, and a fixed contamination gate with sample-unit auditing separates retained signal from "
     "composition-driven discrimination. The methods expose assumptions and failure boundaries; they "
     "do not certify a mechanistic or clinical claim or replace sound design and independent validation.")

# ================= DECLARATIONS =================
h1("Declarations")
h2("Funding")
body("No specific external funding was received for this study.")
h2("Competing interests")
body("The authors declare that they have no competing financial or non-financial interests.")
h2("Ethics approval and consent to participate")
body("This study used only de-identified public data and previously published datasets; no new human "
     "or animal work was performed, and no new ethical approval was required.")
h2("Consent for publication")
body("Not applicable.")
h2("Data and code availability")
body("All public datasets are available from GEO under accessions GSE143272, GSE16969, GSE32534, "
     "GSE63808, GSE134697, GSE168375, GSE190452, GSE205661, GSE272142, GSE186334, GSE162092 and "
     "GSE211119. The R bridge, Python closed-loop scripts, per-replicate outputs and final tables are "
     "provided in the reproducibility package.")
h2("Author contributions")
body("Z.L. conceived the study, conducted the audit and computational analyses, implemented the "
     "guardrails and wrote the manuscript. J.Y. supervised the work, interpreted the results and "
     "revised the manuscript. Both authors read and approved the final manuscript.")
h2("Acknowledgments")
body("The authors thank the investigators and repositories that made the public datasets available.")
h2("Use of generative AI")
body("During preparation of this manuscript, the authors used Doubao (ByteDance) to assist with code "
     "structuring, language refinement and manuscript formatting. The authors critically reviewed and "
     "edited all generated content, verified every numerical result against the underlying analysis, "
     "and take full responsibility for the accuracy and integrity of the work.")

# ================= FIGURE LEGENDS =================
h1("Figure legends")
legends = [
 ("Figure 1.", "Three silent failure modes and their guardrails. Schematic overview of direction-mixed "
  "pathway scoring, shared-reference reversal analysis and composition confounding, showing the "
  "recommended workflow without implying prospective registration of the rules."),
 ("Figure 2.", "Direction-resolved scoring across five simulation stages. (A) Direction-error rates "
  "across suppressor-up settings; (B) aggregate false activation in 2,700 suppressor-up datasets with "
  "Wilson 95% intervals; (C) true positives under driver-only and opposing-arm activation; (D) any-"
  "direction false positives for net scores under concordant up-regulation; (E) false activation with "
  "block-correlated and independent genes; (F) merged and net associations in two bulk cohorts and one "
  "single-nucleus dataset at cell and donor levels."),
 ("Figure 3.", "Shared-reference calibration, power and misspecification. (A) Type-I error across rho; "
  "(B) power at rho = 0.5; (C) rejection when assumed rho differs from true rho; (D) same-model error "
  "under heteroscedastic, heavy-tailed and gene-correlated noise; (E, F) observed reversal fractions "
  "and marginal null distributions for human TD139 and Tau22 Lgals3-knockout analyses."),
 ("Figure 4.", "Biomarker reanalysis after sample-unit auditing. (A) External AUCs of pre-gate and "
  "post-gate panels with paired bootstrap intervals; (B) fixed-Poisson pseudo-bulk stress with "
  "simulation percentile bands; (C) mean AUC at a 20-percentage-point gap across six noise scenarios; "
  "(D) apparent and grouped cross-validated blood-model AUCs after excluding the labelled duplicate."),
 ("Figure 5.", "Closed-loop on the audited GSE32534 dataset. (A) B1 direction divergence: undirected "
  "merged delta (all 25 down) versus direction-resolved arm-net delta (20 up, 5 down), with all Welch "
  "P > 0.05; (B) B3 gate diagnostic of 1,366 candidates, showing that 79.6% have partial P > 0.05 and "
  "the flag rate is power-limited at n = 10 rather than a contamination rate."),
 ("Figure 6.", "Two external reversal-rate instances. (A-C) GSE162092 and (D-F) GSE211119, with "
  "contrast geometry, marginal null and rho sensitivity. Both use nominal exploratory filters; "
  "GSE211119 yielded zero doubly-hit genes under BH q < 0.05, and all p-values are marginal."),
]
for lead, rest in legends:
    p = doc.add_paragraph()
    r1 = p.add_run(lead + " ")
    _set_font(r1, 11, bold=True)
    r2 = p.add_run(rest)
    _set_font(r2, 11)
    p.paragraph_format.space_after = Pt(6)

# ================= INSERT FIGURES =================
h1("Figures")
fig_files = [
    (GUARD_FIG + r"\Figure_1_silent_failures_guardrails.png", "Figure 1"),
    (GUARD_FIG + r"\Figure_2.png", "Figure 2"),
    (GUARD_FIG + r"\Figure_3.png", "Figure 3"),
    (GUARD_FIG + r"\Figure_4.png", "Figure 4"),
    (PLANC_FIG + r"\Figure_5_closed_loop.png", "Figure 5"),
    (GUARD_FIG + r"\Figure_5_external_reversal_instances.png", "Figure 6"),
]
for path, label in fig_files:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    run.add_picture(path, width=Cm(16))
    cap = doc.add_paragraph()
    cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    cr = cap.add_run(label)
    _set_font(cr, 11, bold=True)
    cap.paragraph_format.space_after = Pt(12)

# ================= REFERENCES =================
h1("References")
for i, (_, text) in enumerate(REFS, start=1):
    p = doc.add_paragraph()
    r = p.add_run(f"{i}. {text}")
    _set_font(r, 10.5)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.left_indent = Cm(0.75)
    p.paragraph_format.first_line_indent = Cm(-0.75)

out = r"C:\Users\19367\Desktop\小胶质细胞脂滴累积（LDAM）联合铁死亡在海马起源颞叶癫痫中的生信研究\2026-12-12_PlanC_Guardrails_First\01_Manuscript\PlanC_Guardrails_Manuscript.docx"
doc.save(out)
print("SAVED", out)
print("paragraphs:", len(doc.paragraphs), "refs:", len(REFS))
