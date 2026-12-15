"""Build the bilingual analysis report from the final numeric tables."""
from core import *
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

D=Document();sec=D.sections[0];sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Inches(1)
for name,size in [('Normal',12),('Title',18),('Heading 1',15),('Heading 2',13),('Caption',10),('Header',9),('Footer',9)]:
    st=D.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor(0,0,0);st.font.bold=name.startswith('Heading')
    rf=st.element.get_or_add_rPr();ff=rf.find(qn('w:rFonts'))
    if ff is None:ff=OxmlElement('w:rFonts');rf.insert(0,ff)
    for k in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:ff.attrib.pop(qn('w:'+k),None)
    for k in ['ascii','hAnsi']:ff.set(qn('w:'+k),'Times New Roman')
    ff.set(qn('w:eastAsia'),'Noto Serif CJK SC')
    st.paragraph_format.line_spacing=1.1;st.paragraph_format.space_after=Pt(6)
    if name.startswith('Heading'):st.paragraph_format.space_before=Pt(12)
for b in D.styles['Title'].element.xpath('./w:pPr/w:pBdr/w:bottom'):b.set(qn('w:val'),'nil')
p=sec.footer.paragraphs[0];p.alignment=1;r=p.add_run();fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');r._r.addnext(fld)
def para(t,style=None):return D.add_paragraph(t,style)
def h(t):D.add_heading(t,1)
def page(t):
    p=D.add_heading(t,1);p.paragraph_format.page_break_before=True
def table(headers,rows,widths=None):
    t=D.add_table(rows=1,cols=len(headers));t.autofit=False
    if widths:
        for col,w in zip(t.columns,widths):col.width=Inches(w)
    pr=t.rows[0]._tr.get_or_add_trPr();rep=OxmlElement('w:tblHeader');pr.append(rep)
    for i,txt in enumerate(headers):t.rows[0].cells[i].text=str(txt)
    for row in rows:
        c=t.add_row().cells
        for i,v in enumerate(row):c[i].text=str(v)
    for n,row in enumerate(t.rows):
        for j,c in enumerate(row.cells):
            if widths:c.width=Inches(widths[j])
            tc=c._tc.get_or_add_tcPr();bd=OxmlElement('w:tcBorders')
            for edge in ['top','left','bottom','right']:
                e=OxmlElement('w:'+edge);e.set(qn('w:val'),'single');e.set(qn('w:sz'),'4');e.set(qn('w:color'),'D9D9D9');bd.append(e)
            tc.append(bd);sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E9EDF1' if n==0 else 'FFFFFF');tc.append(sh)
            for p in c.paragraphs:
                p.paragraph_format.space_after=Pt(2);p.paragraph_format.space_before=Pt(2)
                for r in p.runs:r.font.size=Pt(10.5);r.bold=n==0
    return t
def pic(name,caption,width=6.5):
    p=D.add_paragraph();p.paragraph_format.keep_with_next=True;p.add_run().add_picture(str(ROOT/'figures'/(name+'.png')),width=Inches(width));para(caption,'Caption')
def pval(v):return '≤1×10⁻¹⁰' if v<=1e-10 else f'{v:.3g}'
def ci(a):return f'{a.beta:.3f} ({a.CI_low:.3f}, {a.CI_high:.3f})'
def get_g(source,co,model,collection='KEGG'):
    term='KEGG_OXIDATIVE_PHOSPHORYLATION' if collection=='KEGG' else 'HALLMARK_OXIDATIVE_PHOSPHORYLATION'
    return G[(G.source==source)&(G.cohort==co)&(G.model==model)&(G.term==term)].iloc[0]
G=pd.read_csv(O/'GSEA_all.tsv',sep='\t');S=pd.read_csv(O/'OXPHOS_ssGSEA.tsv',sep='\t');E=pd.read_csv(O/'six_gene_expression.tsv',sep='\t')

para('OXPHOS复核与审稿回复','Title')
para('剔除GSE53306：GSE38713（UC）与GSE98895（代谢综合征）\n2026年12月6日')
h('最重要的结论')
para('本次重点是氧化磷酸化（OXPHOS）。按PDIA6表达中位数划分高低组后，UC的OXPHOS仍偏向低PDIA6组，MS仍偏向高PDIA6组，与原Fig. 9的方向一致。协变量调整后的证据则依赖表达矩阵、基因集及免疫组成的处理方式，不能写成“在两种疾病中均存在稳定且独立的OXPHOS关联”。')
rr=[]
for co,cn in [('GSE38713','UC'),('GSE98895','MS')]:
    for model,label in [('median_high_low','中位数高低组'),('full','连续PDIA6，完全调整')]:
        a=get_g('supplied_matrix',co,model);rr.append([cn,label,f'{a.NES:.3f}',pval(a.P),pval(a.BH_q)])
table(['队列','分析','NES','名义P','BH q'],rr,[.55,2.25,.8,1.35,1.55])
para('上述为同一份用户提供的合并表达矩阵中保留两队列后的KEGG结果。完全调整在UC病例内纳入年龄、性别、炎症活动及2个免疫组成主成分，在MS病例内纳入年龄及2个免疫组成主成分。两种分析使用不同的基因排序，不能互换其NES和P值。','Caption')
para('原文引用值：UC NES=−1.817、adjusted P=0.0114；MS NES=1.721、adjusted P=0.0299。这些数字按用户提供的历史结果列出，不能宣称本次逐项复现了原始运行。新分析更改了独立统计单位、排序与FDR检验范围。')
para('去除GSE53306后，保留队列按队列单独计算的结果不会因少了另一个队列而必然改变。这里重新完成了计算，并保留不显著、方向改变和敏感性分析结果。该删减发生于查看既有结果之后，属于修订阶段的探索性限制分析。')

page('1. 样本、输入与质控')
table(['队列/组别','原始活检或标本','独立受试者','质控后标本','质控后受试者'],[['UC / HC','13','13','12','12'],['UC / UC','30','23','30','23'],['MS / HC','20','20','20','20'],['MS / MS','20','20','20','20']],[1.15,1.3,1.25,1.4,1.4])
para('合计83份标本、76位受试者；使用原始CIBERSORT P<0.05后为82份标本、75位受试者。GSE38713中7位UC受试者有受累/非受累配对活检，依据样本标题及年龄、性别、病程、治疗等相符信息建立患者映射。先在患者同一疾病状态内取均值，再在患者层面分析，避免将重复活检当作独立患者。所有患者映射随数据包提供。')
para('主要输入为已提供merge.normalzie.txt的两队列子矩阵（10,935基因×83标本）；并用两套独立GEO处理后表达矩阵作敏感性分析。仅删除列不能撤销合并矩阵历史上的联合标准化或批次校正；现有文件不能完整追溯该矩阵的生成步骤。因此本次不能表述为“从原始数据完全重建了不含GSE53306的上游预处理”。')
para('CIBERSORT采用已提供v1.03脚本与547基因、22细胞类型参考矩阵ref.txt；匹配385个参考基因。输入最大值17.010<50，触发脚本2^Y分支；原调用为100次置换、QN=FALSE。主要分析沿用完整原始输出中的细胞比例与P值，排除GSM948561（P=0.11）。原始随机种子和运行依赖版本无法核实。')
para('独立NuSVR核对83份标本，70份比例差异<10⁻⁸，最大差0.00722，不称完全复现。仅用保留标本的表达值池生成1,000次空分布，P=(1+超越次数)/1,001；79份标本通过，3份原通过标本改为未通过（2份HC及1份仍有另一活检的UC），剩73位受试者。')
para('GSE38713有年龄、性别、疾病活动、病程、病变范围和治疗信息；GSE98895有年龄，但没有可用性别及个体炎症严重度变量。MS病例平均49.15岁、对照30.75岁；共同年龄范围25–42岁仅含5例MS与20例HC，协变量调整仍受重叠不足限制。未将患者专有的病程或治疗编码给健康对照。')

page('2. 与原Fig. 9最接近的高低组分析')
pic('Fig1_OXPHOS_median_split','图1. 患者层面的PDIA6高低组KEGG OXPHOS富集。UC：高12例、低11例；MS：高10例、低10例。横轴为全基因排序，高PDIA6组相对上调基因在左侧；竖线为OXPHOS成员，曲线为运行富集分数。NES<0对应低PDIA6组。')
para('按疾病队列内病例的PDIA6中位数分组，中位数相等者划入高表达组；排序量为高组减低组的平均标准化表达差。未按差异表达显著性过滤基因，并从排序中移除PDIA6本身。该分析保留了原结果的比较方向，但不是原始GSEA会话的完全重放。')
para('以全部160个满足覆盖阈值的KEGG通路为BH校正范围：UC有34个、MS有6个通路q<0.05。不能继续套用历史导出表的“17/33与8/26”；也不能仅对展示通路重新校正。历史表是否为筛选后的输出，现有数字本身不能判定。')
mc=pd.read_csv(O/'MS_KEGG_OXPHOS_numerical_sensitivity.tsv',sep='\t');mm=mc[mc.sample_size==101];prec=mc[mc.sample_size==1001].iloc[0]
para(f'MS的主要KEGG OXPHOS q=0.04949，接近阈值。固定数据、使用10个连续随机种子，q范围{mm.BH_q.min():.5f}–{mm.BH_q.max():.5f}，{sum(mm.BH_q<.05)}/10次小于0.05；将多层抽样sample_size提高到1,001后，P={prec.P:.5f}、BH q={prec.BH_q:.5f}。因此应报告具体数值及数值敏感性，避免将阈值附近的结果写成确定结论。')

page('3. 调整后GSEA与表达矩阵敏感性')
pic('Fig2_OXPHOS_adjusted','图2. 病例内连续PDIA6的完全调整GSEA。对每个基因拟合含PDIA6及协变量的线性模型，以HC3稳健标准误对应的有符号t统计量排序。图示主要输入；正NES为随PDIA6增加而正向关联的基因富集。')
table(['独立GEO输入','排序','NES','名义P','BH q'],[[co.replace('GSE38713','UC').replace('GSE98895','MS'),'高低组' if model=='median_high_low' else '完全调整',f'{get_g("independent_GEO",co,model).NES:.3f}',pval(get_g('independent_GEO',co,model).P),pval(get_g('independent_GEO',co,model).BH_q)] for co in ['GSE38713','GSE98895'] for model in ['median_high_low','full']],[1.25,1.25,.8,1.5,1.7])
para('独立GEO输入仍给出高低组UC负向、MS正向的KEGG OXPHOS结果，但MS的BH q=0.403，未达到调整阈值。完全调整后，UC的KEGG方向从负转为正且不显著；MS仍正向但不显著。不同表达矩阵具有不同基因覆盖，因此NES与q均可改变，不能在同一段中将不同来源的最小P值合并为一个结果。')

page('4. OXPHOS敏感性结果')
pic('Fig3_OXPHOS_sensitivity','图3. 完整KEGG通路范围内的OXPHOS敏感性。星号表示该次运行的BH q<0.05；灰格为不适用。部分UC模型在提供的合并矩阵中显著，而独立GEO输入未维持同一结论。全部通路结果与排序文件随附。')
para('主要输入的UC完全调整KEGG OXPHOS q=0.243；改用受累黏膜、加入病程/病变范围/治疗、排除唯一系统激素使用者时，q分别为4.46×10⁻⁵、0.0209和0.00273。改用CLR组成变换时q约0.011–0.013。然而独立GEO表达输入未支持这些调整后负向结果。上述模型比较用于揭示敏感性，不能据显著性选择最终模型。')
para('基因集定义也影响结果：完全调整后的Hallmark OXPHOS GSEA在主要输入中UC NES=−1.022、q=0.536，MS NES=1.633、q=0.00378；独立GEO输入中UC NES=2.094、q=1.30×10⁻⁷，MS NES=1.569、q=0.0127。Hallmark和KEGG不是相同基因集；不能仅以其中一个结果代表所有OXPHOS分析。')

page('5. 通路评分的效应量和不确定性')
pic('Fig4_OXPHOS_score_effects','图4. Hallmark OXPHOS ssGSEA评分与PDIA6的标准化回归系数及点估计95%CI。全部受试者模型包括疾病状态；病例内模型另于UC纳入炎症活动。星号为每个基因的50项Hallmark BH q<0.05。')
rr=[]
for co,cn in [('GSE38713','UC'),('GSE98895','MS')]:
    for subset,label in [('all','全部受试者'),('cases','仅病例')]:
        a=S[(S.cohort==co)&(S.source=='supplied_matrix')&(S.subset==subset)&(S.model=='full')].iloc[0];rr.append([cn,label,ci(a),pval(a.P),pval(a.q_50)])
table(['队列','范围','标准化β (95%CI)','P','BH q₅₀'],rr,[.5,1.2,2.6,1.1,1.1])
para('全部受试者的Pearson相关为UC r=−0.607（95%CI −0.782至−0.344）、MS r=0.605（0.361至0.771），同时包含组间和组内差异，不能等同病例内关联。MS全部受试者完全调整结果在300个“6基因×50通路”检验范围内仍显著（q=0.0477），但MS病例内的同类评分关联不显著。')
para('独立GEO评分模型亦为MS全部受试者显著（β=0.569，95%CI 0.326–0.811，q₅₀=0.000538），病例内不显著（q₅₀=0.737）。年龄共同范围仅25人，主要输入β=0.368（−0.085–0.821），P=0.106、q₅₀=0.390。评分回归与GSEA的检验空假设不同。')

page('6. 免疫组成与表达结果')
cc=pd.read_csv(O/'cell_fractions.tsv',sep='\t');rr=[]
for co,cn in [('GSE38713','UC'),('GSE98895','MS')]:
    z=cc[(cc.cohort==co)&(cc.variant=='primary')].sort_values('q').head(3)
    for _,a in z.iterrows():rr.append([cn,a.cell,f'{a.difference:.2f} ({a.CI_low:.2f}, {a.CI_high:.2f})',pval(a.P),pval(a.q)])
table(['队列','细胞类型','中位数差，百分点 (95%CI)','P','BH q₂₂'],rr,[.45,2.05,2.3,.85,.85])
para('以上列出每队列q最小的3种细胞；全22种已提供。主要比较中UC有3种、MS有5种细胞q₂₂<0.05。差值为病例中位数减对照中位数，CI为5,000次患者重采样百分位区间，P来自双侧Mann–Whitney检验。秩检验并非对中位数差的同一个检验，零膨胀时可能出现中位数差CI包含0而秩检验显著。')
para('CIBERSORT比例是参考免疫组分内部的相对构成，并非组织总细胞中的绝对占比。UC结肠组织与MS血液样本的比例不能直接作跨组织定量比较。为避免22个和为1的比例同时入模产生奇异性，主要模型纳入平方根变换后的前2个组成主成分；另检验1/3个PC及CLR伪计数10⁻⁴/10⁻³。原始比例输出、无质控过滤、受累黏膜及初始immune.csv替代比例均有单独敏感性表。')
rr=[]
for co,cn in [('GSE38713','UC'),('GSE98895','MS')]:
    for source,sn in [('supplied_matrix','提供矩阵'),('independent_GEO','独立GEO')]:
        a=E[(E.cohort==co)&(E.source==source)&(E.gene=='PDIA6')&(E.model=='full')].iloc[0];rr.append([cn,sn,ci(a),pval(a.P),pval(a.q_6)])
table(['队列','输入','病例–对照β (95%CI)','P','BH q₆'],rr,[.45,1.05,2.75,1.15,1.1])
para('提供矩阵的上游转换未完整核实，单位记为标准化表达单位；独立GEO为log₂尺度。原先MS的0.256（−0.123至0.635）、P=0.179对应独立GEO输入，本次复算一致。表达差异不能替代OXPHOS证据；删除“两个UC发现队列均显著”的旧表述。')

page('7. 炎症活动和模块选择')
aa=pd.read_csv(O/'UC_activity.tsv',sep='\t');rr=[]
for _,a in aa[aa.feature.isin(['PDIA6','OXPHOS_ssGSEA'])].iterrows():rr.append(['提供矩阵' if a.source=='supplied_matrix' else '独立GEO','OXPHOS评分' if a.feature=='OXPHOS_ssGSEA' else a.feature,f'{a.difference:.3f} ({a.CI_low:.3f}, {a.CI_high:.3f})',pval(a.P),pval(a.q)])
table(['输入','指标','活动期–非活动期中位数差 (95%CI)','P','BH q'],rr,[1.0,1.15,2.65,.85,.85])
para('炎症活动比较限于UC受累黏膜：15位活动期与8位非活动期患者。PDIA6在提供矩阵中P=0.384，但独立GEO中q₆=0.015；OXPHOS评分在前者P=0.087、后者P=0.00739。评分为未归一化ssGSEA ES，不能跨表达矩阵直接比较其绝对差值。活动严重度证据具有输入依赖性。')
para('归档WGCNA分配仅含两队列76位受试者及8,539共同基因：unsigned Pearson、power 4/5、minModuleSize 60、deepSplit 2、mergeCutHeight 0.25、maxBlockSize 5,000、seed 20261128。当前重算模块主成分和关联，未重运行原R模块切分。')
ms=pd.read_csv(O/'module_selection.tsv',sep='\t');rr=[]
for _,a in ms[ms.rule.isin(['positive_both_nominal','positive_both_BH','same_direction_nominal'])].iterrows():rr.append([a.power,{'positive_both_nominal':'均正向，P<0.05','positive_both_BH':'均正向，BH q<0.05','same_direction_nominal':'同方向，P<0.05'}[a.rule],a.modules,a.genes,'PDIA6, NR3C2' if 'positive_both' in a.rule else '5个基因（见下文）'])
table(['power','模块选择规则','模块数','基因数','原6基因的保留情况'],rr,[.55,1.8,.6,.7,2.85])
para('两病均正相关且名义P<0.05时，power 4/5均保留PDIA6与NR3C2，基因集合Jaccard=0.670；均正相关且各队列模块BH q<0.05时为0.551。允许共同负向模块后，另外保留TPST2、EPB41L3和KIAA1715，但AP3D1未包含于这些选择集合。该结果说明模块选择规则会改变候选基因集合。原始“蓝模块”的逐基因分配不可核实，不能将本分析表述为其精确稳定性验证，也未重新训练六基因分类器。')

page('8. Methods 2.6–2.7 replacement text')
methods=[
'Analyses were restricted to GSE38713 (UC) and GSE98895 (metabolic syndrome). GSE53306 was excluded from the present recalculations. We analysed 43 UC-cohort biopsies from 36 participants and 40 MS-cohort specimens from 40 participants. The primary expression input was the retained two-cohort subset of the supplied normalized matrix (10,935 genes); independent cohort-specific GEO gene-expression matrices were evaluated separately. Restricting the supplied matrix does not reverse its historical joint preprocessing, whose complete provenance could not be verified. For independent GEO inputs, GSE38713 processed values were retained; GSE98895 probes with a nonpositive value in any specimen were removed before log2 transformation. Unambiguous probe-to-symbol mappings were used, probes for each symbol were averaged, and finite nonconstant genes were retained. The archived preparation code is provided. Paired UC biopsies were averaged within participant and disease state before participant-level inference; clinical variables were checked for consistency within participant.',
'Relative immune fractions were taken from the supplied complete CIBERSORT v1.03 output, using the accompanying 547-gene, 22-cell reference. Of the reference genes, 385 were present in the mixture. The script applied its 2^Y branch because the mixture maximum was below 50. The supplied call used 100 permutations and quantile normalization disabled. Fractions were nonnegative and summed to one within numerical tolerance. The primary QC threshold was the supplied deconvolution P<0.05, retaining 42 UC biopsies from 35 participants and all 40 MS specimens. Historical P=0 values were treated as finite-permutation outputs, not exact zero probabilities. An independent NuSVR implementation and a new 1,000-draw null based solely on the retained specimens were used for sensitivity assessment; the latter used (1+exceedances)/(1,001). Original and newly computed QC values were kept separate.',
'Cell-fraction contrasts are reported as case-minus-control median differences in percentage points with 5,000-replicate participant-bootstrap percentile 95% confidence intervals. P values are from two-sided Mann–Whitney rank tests, which test a different estimand from the median-difference interval. Pearson correlations are accompanied by Fisher-transformation 95% intervals. Linear models used HC3 robust standard errors and residual-df t inference. Main composition adjustment used two principal components of square-root-transformed fractions; one/three PCs and two-PC centred-log-ratio representations with pseudocounts 10−4 or 10−3 were sensitivity models. UC models included age and sex, and within-case models additionally included disease activity. MS models included age. UC within-case sensitivities additionally included disease duration, pancolitis, and azathioprine/systemic-steroid treatment, with separate exclusion of the single systemic-steroid recipient. Disease-specific covariates were not assigned to controls.',
'Single-sample pathway activity was estimated by ssGSEA rather than the GSVA algorithm. We used GSEApy 1.3.2, rank-based sample normalization and rank correlation normalization, weight=0.25, minimum/maximum matched sizes=15/500, no permutations, and raw ES. Scores were computed per specimen and aggregated by participant. The six signature genes, including LNPK as the matrix symbol for KIAA1715, were removed from the scoring universe and gene sets to avoid direct part–whole correlation. Gene–pathway coefficients were standardized within each analysis subset. Across-participant models included disease status; case-only models were reported separately. Gaussian kcdf and abs.ranking were not ssGSEA parameters in these recalculations. [[FN1]]',
'Preranked GSEA used GSEApy 1.3.2 adaptive multilevel inference, weight=1, sample_size=101, 1,000 initial simple draws, eps=10−10, one thread and seed=20261206. No differential-expression P-value filter was applied and PDIA6 was excluded from the ranked universe. A descriptive median-split analysis ranked genes by mean high-minus-low normalized expression among cases; ties at the PDIA6 median were assigned to the high group. The principal covariate-sensitive ranking used signed HC3 t statistics for continuous PDIA6 among cases. We report ES, NES, nominal P, software-reported q, separately recomputed BH q, and a BY sensitivity correction. Values at the numerical lower bound are identified explicitly. These competitive random-gene-set tests do not constitute phenotype permutations preserving within-participant gene correlation. [[FN2]]',
'We used the archived Hallmark GMT (50 sets), supplied KEGG GMT (186 sets) and supplied GO GMT (10,461 sets). Release labels could not be recovered reliably, so the exact files and their SHA-256 hashes, term sizes and matched-gene coverage are provided; no current database release was substituted. For the primary expression matrix, 160 KEGG sets, 50 Hallmark sets and 4,365 GO sets met the 15–500 matched-gene criterion for the relevant GSEA families. BH correction was applied separately within each cohort, expression input, analysis subset and model: 22 cell comparisons per contrast, six expression contrasts, 22 cell correlations per signature gene (with a 132-test family also supplied), and 50 Hallmark score associations per signature gene (with a 300-test family also supplied). Non-estimable score tests retained their planned slots using P=1 only in the correction denominator, with estimates and displayed P left missing. Historical nine-term corrections are supplied for comparison. GSEA correction used all eligible sets within each collection and run, before selecting pathways for display; it was not restricted to exported or significant terms. These corrections do not control one global FDR across all sensitivity models.',
'Module-selection sensitivity used archived two-cohort unsigned WGCNA assignments at powers 4 and 5, with recomputed eigengenes and module–disease associations. We compared positive-in-both, same-direction, nominal-P and module-BH selection rules, and reported signature-gene retention and Jaccard overlap. The original blue-module assignment could not be recovered; this analysis therefore evaluates alternate module-selection rules rather than exactly reproducing that assignment or repeating classifier selection. The cohort restriction and model sensitivities were introduced during revision after examining earlier results and are exploratory.'
]
for t in methods:para(t)

page('9. Formal response to the reviewer')
response=[
'We thank the reviewer for highlighting the incomplete reporting of CIBERSORT, pathway scoring and GSEA, and the need to examine cellular composition and inflammatory activity. We have recalculated the analyses using GSE38713 and GSE98895, excluding GSE53306. The revised analysis contains 76 independent participants before deconvolution QC and 75 after the supplied QC criterion. The cohort restriction was introduced during revision after review of earlier results and is presented as an exploratory restricted analysis. Only one UC discovery cohort remains in these analyses.',
'The accompanying methods and tables specify the expression inputs, participant mapping, reference matrix, preprocessing that can be verified from the supplied scripts, QC thresholds, software versions, random seeds, gene-set files and hashes, and multiplicity families. We distinguish the supplied CIBERSORT results from an independently implemented coefficient check and newly generated QC sensitivity. We also clarify that the single-sample scores were obtained with ssGSEA, rather than conflating the GSVA software framework with the GSVA algorithm. Effect sizes, pointwise 95% confidence intervals and unadjusted and adjusted P values are provided in the complete tables, including nonsignificant results.',
'OXPHOS was the focal pathway comparison. In the participant-level PDIA6 median-split analysis using the supplied expression matrix, KEGG OXPHOS was enriched toward the low-PDIA6 group in UC (NES=−2.358, nominal P=1.70×10−8, BH q=1.40×10−6; 23 cases) and toward the high-PDIA6 group in MS (NES=1.722, nominal P=0.00178, BH q=0.0495; 20 cases). These directions agree with the historical Fig. 9 description. The new estimates are not represented as an exact reproduction of the historical GSEA session. Correction was performed across all 160 eligible KEGG pathways within each cohort and run, not only pathways selected for presentation. The MS KEGG result lies close to the BH threshold: across ten seeds its q ranged from 0.0167 to 0.0525, and a larger multilevel sample_size of 1,001 gave q=0.0360. We therefore retain the numerical qualification.',
'The adjusted results were less uniform. With continuous PDIA6, age, sex, inflammatory activity and two composition PCs in UC, KEGG OXPHOS had NES=−1.400, nominal P=0.0502 and BH q=0.243. With age and two composition PCs in MS, the corresponding values were NES=1.544, nominal P=0.00456 and BH q=0.240. Independent cohort-specific GEO expression inputs retained the median-split directions, but MS KEGG OXPHOS did not meet the BH threshold (q=0.403); the fully adjusted UC KEGG estimate changed direction and was nonsignificant. Hallmark OXPHOS also differed from KEGG: adjusted Hallmark GSEA remained positive in MS in both expression inputs, whereas the UC result changed with the input. These results support a descriptive direction of enrichment in the high/low comparisons, but not a uniformly robust independent association across preprocessing choices, gene-set definitions and covariate models.',
'For Hallmark OXPHOS scores, all-participant and within-case analyses are reported separately. In the supplied matrix, the fully adjusted all-participant MS coefficient was 0.392 SD per SD of PDIA6 (95% CI 0.138–0.645; P=0.00350; BH q across 50 Hallmarks=0.0346, and across 300 six-gene–Hallmark tests=0.0477). Within MS cases, however, the adjusted coefficient was 0.243 (−0.823 to 1.309; P=0.634). Within UC cases it was 0.038 (−0.330 to 0.406; P=0.827). The across-group result therefore does not establish a similarly precise within-case relationship. MS age overlap was limited, and restricting analysis to the shared age range left only five MS cases; this sensitivity was correspondingly imprecise.',
'The adjusted PDIA6 case–control contrast also depended on cohort. In GSE38713, the supplied-matrix estimate remained positive after age, sex and composition adjustment (0.546 normalized-expression units, 95% CI 0.357–0.734; P=1.95×10−6). In GSE98895 it attenuated to 0.233 (−0.115 to 0.581; P=0.182). The independent GEO matrix gave 0.256 (−0.123 to 0.635; P=0.179), consistent with the previously quoted MS sensitivity estimate. Disease-activity analyses and additional UC duration, extension and treatment models are provided without imputing these patient-specific covariates in healthy controls.',
'Module-selection sensitivity showed that candidate membership varied when positive-only versus same-direction modules and nominal versus BH criteria were used. PDIA6 and NR3C2 were retained under the shared-positive rules at both archived powers; the corresponding gene-set Jaccard overlaps were 0.670 for nominal-P selection and 0.551 for BH selection. Allowing jointly negative modules admitted additional signature genes. Because the original blue-module membership was unavailable, we do not claim exact replication of that module or stability of the complete six-gene selection pipeline.',
'Finally, the supplied merged expression matrix may retain effects of historical preprocessing involving subsequently excluded cohorts. Column restriction cannot remove those effects. Independent GEO matrices are therefore shown as a separate sensitivity analysis, and limitations from incomplete preprocessing provenance, inferred cell fractions, limited covariate overlap, small within-case samples and exploratory model comparisons are retained. These transcriptomic associations do not establish cell-intrinsic mitochondrial function or a causal effect of PDIA6 on OXPHOS.'
]
for t in response:para(t)

page('10. Fig. 9 wording and reproducibility')
h('Suggested Results text')
para('In the restricted two-cohort reanalysis, participant-level median-split GSEA showed KEGG oxidative phosphorylation enrichment toward lower PDIA6 expression in UC (NES=−2.358, BH q=1.40×10−6) and higher PDIA6 expression in MS (NES=1.722, BH q=0.0495). These directions agreed with the historical Fig. 9 comparison. However, the MS KEGG result was close to the multiplicity threshold and did not remain significant using the independent GEO expression input. Fully adjusted continuous-PDIA6 KEGG analyses did not meet the BH threshold in either cohort. OXPHOS findings varied with the expression input, gene-set definition and covariate representation and are therefore interpreted as exploratory associations.')
h('Suggested Fig. 9 legend')
para('Participant-level GSEA of KEGG oxidative phosphorylation by PDIA6 expression in GSE38713 and GSE98895, after exclusion of GSE53306. The descriptive analysis uses median-defined high- and low-PDIA6 case groups and ranks genes by mean high-minus-low normalized expression. The adjusted analysis ranks genes by signed HC3 t statistics for continuous PDIA6 with clinical and immune-composition covariates. PDIA6 is excluded from the ranking universe. Lines show running ES and vertical ticks show matched pathway genes. NES, nominal P and BH q are displayed; BH adjustment includes the entire eligible KEGG family within each cohort and run. Negative NES denotes enrichment toward lower PDIA6. The two ranking analyses are shown separately and are not interchangeable.')
page('11. 复现与文件对应')
table(['内容','主要文件'],[['GSEA全量、FDR与leading edge','results/GSEA_all.tsv; results/GSEA_design.tsv'],['OXPHOS核心结果、数值稳定性','results/OXPHOS_GSEA.tsv; results/MS_KEGG_OXPHOS_numerical_sensitivity.tsv'],['评分效应、CI与组成敏感性','results/OXPHOS_ssGSEA.tsv; results/OXPHOS_score_sensitivity.tsv'],['22细胞、6基因及相关分析','results/cell_fractions.tsv; results/six_gene_expression.tsv; results/gene_cell_correlations.tsv'],['模块、样本与文件校验','results/module_selection.tsv; inputs/sample_metadata_and_fractions.tsv; results/input_manifest.tsv'],['可编辑回复与全部可读表格','reviewer_response_EN.md; methods_2_6_2_7_EN.md; tables_CSV/']],[2.45,4.05])
para('运行顺序、固定依赖与随机种子见README.md和requirements.txt。所有图均有PNG和矢量PDF。每项GSEA保存完整排序文件；所有可估计及不可估计的通路检验均有标识。该数据包复现的是当前两队列计算，不能补足未保存的历史预处理会话或原始蓝模块分配。')

out=ROOT/'OXPHOS_两队列重分析与审稿回复.docx';D.save(out)
import subprocess
helper=Path('/home/agent/.codex/skills/builtins/documents/scripts/insert_note.py')
if helper.exists():
    notes=[('[[FN1]]','GSEApy, “Developmental Guide,” ssGSEA API, accessed December 6, 2026. The exact implementation and parameters used here are also recorded in scripts/reanalyse.py and requirements.txt.'),('[[FN2]]','GSEApy, “Developmental Guide,” prerank multilevel inference, accessed December 6, 2026. Current results were generated with GSEApy 1.3.2, rather than the historical GSEA session.')]
    for marker,txt in notes:
        tmp=ROOT/'report_with_note.docx'
        subprocess.run([sys.executable,str(helper),str(out),'--kind','footnote','--marker',marker,'--text',txt,'--link-text','Developmental Guide','--link-url','https://gseapy.readthedocs.io/en/latest/run.html','--out',str(tmp)],check=True)
        tmp.replace(out)
(ROOT/'reviewer_response_EN.md').write_text('\n\n'.join(response)+'\n')
(ROOT/'methods_2_6_2_7_EN.md').write_text('\n\n'.join(t.replace(' [[FN1]]','').replace(' [[FN2]]','') for t in methods)+'\n')
print(out)
