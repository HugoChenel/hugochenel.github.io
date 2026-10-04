// Data for the "PhD Research Graph" (src/components/ScienceInterestNetwork.astro).
// The component lays nodes out on rings in the order they are listed here, so the
// order matters: primaries go clockwise from the top, and each run of secondaries
// sits roughly outside its primary. "Connected to" chips are derived from `edges`.

export type NodeKind = 'center' | 'primary' | 'secondary';

export interface GraphNode {
  id: string;
  kind: NodeKind;
  /** Full name: detail-panel title, chips and aria-label. */
  label: string;
  /** Short label drawn inside the circle, one entry per line. */
  lines: string[];
  /** Small caption under the label (centre node only). */
  subtitle?: string;
  tag: string;
  description: string;
  /** The most relevant thing to read on this topic. */
  resource: ResourceId;
  /** Shown in the detail panel as a titled, numbered outline (used by the centre node). */
  outline?: { title: string; items: string[] };
}

export interface Resource {
  type: 'Thesis' | 'Paper' | 'Review' | 'Book chapter' | 'Tutorial';
  year?: string;
  title: string;
  href: string;
  cta: string;
}

// Same titles and URLs as the publications and tutorials listed in src/pages/science.astro.
export const resources = {
  thesis: {
    type: 'Thesis',
    title: 'Machine learning models of cancer dynamics based on transcriptomics data',
    href: 'https://theses.fr/s385051',
    cta: 'View thesis',
  },
  paper: {
    type: 'Paper',
    year: '2026',
    title: 'Data driven network inference and longitudinal transcriptomics unveil dynamic regulation in Chronic Lymphocytic Leukaemia models',
    href: 'https://www.nature.com/articles/s41540-025-00645-4',
    cta: 'Read paper',
  },
  review: {
    type: 'Review',
    year: '2026',
    title: 'Multilayer network approaches to omics data integration in Digital Twins for cancer research',
    href: 'https://www.frontiersin.org/journals/systems-biology/articles/10.3389/fsysb.2026.1776941/abstract',
    cta: 'Read review',
  },
  chapter: {
    type: 'Book chapter',
    year: '2023',
    title: 'Dissecting Cellular Phenotypes in the Tumour Microenvironment through Gene Regulatory Networks: Inference, Analysis and Dynamical Modelling',
    href: 'https://www.researchgate.net/profile/Malvina-Marku-2/publication/376085417_Dissecting_Cellular_Phenotypes_in_the_Tumour_Microenvironment_through_Gene_Regulatory_Networks_Inference_Analysis_and_Dynamical_Modelling/links/6569a2fece88b87031260f18/Dissecting-Cellular-Phenotypes-in-the-Tumour-Microenvironment-through-Gene-Regulatory-Networks-Inference-Analysis-and-Dynamical-Modelling.pdf',
    cta: 'Read chapter',
  },
  bulkTutorial: {
    type: 'Tutorial',
    year: '2025',
    title: 'Bulk RNA-seq analysis with DESeq2',
    href: '/blog/bulk-rna-seq-analysis',
    cta: 'Read tutorial',
  },
  seuratTutorial: {
    type: 'Tutorial',
    year: '2024',
    title: 'Preprocessing scRNA-seq data with Seurat',
    href: '/blog/preprocessing-scrna-seq-data-with-Seurat',
    cta: 'Read tutorial',
  },
} satisfies Record<string, Resource>;

export type ResourceId = keyof typeof resources;

export const nodes: GraphNode[] = [
  {
    id: 'phd', kind: 'center', label: 'Multiscale Cancer Modeling', lines: ['Multiscale', 'Cancer', 'Modeling'], subtitle: 'PhD Research', tag: 'PhD Research', resource: 'thesis',
    description: 'The organizing theme of this graph, not a claim that the thesis builds a complete multiscale patient model. Thesis: Machine learning models of cancer dynamics based on transcriptomics data. CIFRE-funded research at the Cancer Research Center of Toulouse (CRCT), under Dr. Vera Pancaldi and Dr. Andrei Zinovyev.',
    outline: {
      title: 'Thesis introduction',
      items: [
        'Chronic Lymphocytic Leukemia and the Tumor Microenvironment',
        'Transcriptomics technologies and their application in oncology',
        'Computational and machine learning approaches in systems biology',
        'Graph theory and network-based models',
      ],
    },
  },

  // ── Primary (clockwise from top) ──
  {
    id: 'cancer', kind: 'primary', label: 'Cancer Biology', lines: ['Cancer', 'Biology'], tag: 'Primary Domain', resource: 'thesis',
    description: 'The biological setting of the thesis: how cancer cells change state over time and how those states relate to phenotype, approached through cancer systems biology with Chronic Lymphocytic Leukemia as the disease model.',
  },
  {
    id: 'cll', kind: 'primary', label: 'Chronic Lymphocytic Leukemia', lines: ['Chronic', 'Lymphocytic', 'Leukemia'], tag: 'Primary Domain', resource: 'paper',
    description: 'The principal disease model of the PhD, used to study how microenvironmental interactions reshape transcriptional and regulatory states over time.',
  },
  {
    id: 'tme', kind: 'primary', label: 'Tumor Microenvironment', lines: ['Tumor', 'Micro-', 'environment'], tag: 'Primary Domain', resource: 'paper',
    description: 'Immune and stromal interactions that shape cancer-cell survival, signaling, activation and phenotypic adaptation, with a particular focus on CLL.',
  },
  {
    id: 'bio', kind: 'primary', label: 'Bioinformatics', lines: ['Bio-', 'informatics'], tag: 'Primary Domain', resource: 'thesis',
    description: 'Data preprocessing, quality control, differential expression, functional enrichment, pseudobulk aggregation and cell-type annotation across bulk and single-cell RNA-seq data.',
  },
  {
    id: 'trans', kind: 'primary', label: 'Transcriptomics', lines: ['Trans-', 'criptomics'], tag: 'Primary Domain', resource: 'thesis',
    description: 'Bulk RNA-seq, single-cell RNA-seq, CITE-seq and time-series transcriptomics used to study cancer-cell regulation, cellular heterogeneity and tumor-microenvironment dynamics.',
  },
  {
    id: 'multi', kind: 'primary', label: 'Multi-omics', lines: ['Multi-', 'omics'], tag: 'Primary Domain', resource: 'review',
    description: 'Integration of heterogeneous molecular and multimodal measurements, including transcriptomic and protein-level information, within interpretable multiscale models.',
  },
  {
    id: 'dt', kind: 'primary', label: 'Digital Twins', lines: ['Digital', 'Twins'], tag: 'Longer-term Perspective', resource: 'review',
    description: 'A longer-term framework for patient-specific cancer modeling, not something built during the PhD. The thesis explores the computational principles such twins would require: multilayer networks, multiscale representations, uncertainty, and integration of heterogeneous molecular data.',
  },
  {
    id: 'graph', kind: 'primary', label: 'Graph Theory', lines: ['Graph', 'Theory'], tag: 'Primary Domain', resource: 'thesis',
    description: 'Network topology and network analysis applied to biological networks, including multilayer networks that connect several kinds of molecular and cellular interactions.',
  },
  {
    id: 'grn', kind: 'primary', label: 'Gene Regulatory Networks', lines: ['Gene Reg.', 'Networks'], tag: 'Primary Domain', resource: 'paper',
    description: 'Inference and analysis of regulatory interactions from transcriptomic time courses and transcription factor activity, including dynamic network reconstruction with dynGENIE3.',
  },
  {
    id: 'math', kind: 'primary', label: 'Mathematical Modeling', lines: ['Math.', 'Modeling'], tag: 'Primary Domain', resource: 'chapter',
    description: 'Dynamic and mechanistic models of gene regulation over time, built from time-series data and used to explore computational perturbations of the modeled system.',
  },
  {
    id: 'ml', kind: 'primary', label: 'Machine Learning', lines: ['Machine', 'Learning'], tag: 'Primary Domain', resource: 'thesis',
    description: 'Supervised, unsupervised and deep learning approaches used to derive latent representations, connect molecular measurements across scales, and relate transcriptomic states to biological or clinical phenotypes.',
  },

  // ── Secondary (clockwise, grouped by nearest primary) ──
  // Cancer Biology
  {
    id: 'states', kind: 'secondary', label: 'Cellular states', lines: ['Cellular', 'states'], tag: 'Concept', resource: 'thesis',
    description: 'Transcriptional states that cells occupy and move between; the unit used to compare conditions, time points and patients.',
  },
  {
    id: 'csb', kind: 'secondary', label: 'Cancer systems biology', lines: ['Cancer', 'systems', 'biology'], tag: 'Field', resource: 'thesis',
    description: 'Systems-level study of cancer that combines molecular data with computational models to describe how cells and their environment behave as a whole.',
  },
  // Chronic Lymphocytic Leukemia
  {
    id: 'patvar', kind: 'secondary', label: 'Patient variability', lines: ['Patient', 'variability'], tag: 'Concept', resource: 'paper',
    description: 'Differences between patients in how leukemic cells and their microenvironment behave, which any model of CLL dynamics has to account for.',
  },
  {
    id: 'nlc', kind: 'secondary', label: 'Nurse-like cells', lines: ['Nurse-like', 'cells'], tag: 'Biological System', resource: 'paper',
    description: 'Monocyte-derived cells of the CLL microenvironment that support the survival of leukemic cells, studied in autologous culture systems.',
  },
  // Tumor Microenvironment
  {
    id: 'ccc', kind: 'secondary', label: 'Cell-cell interactions', lines: ['Cell-cell', 'interactions'], tag: 'Concept', resource: 'paper',
    description: 'Contacts and exchanges between cancer cells and surrounding cells that drive survival, activation and changes in phenotype.',
  },
  {
    id: 'lr', kind: 'secondary', label: 'Ligand-receptor interactions', lines: ['Ligand-', 'receptor', 'interactions'], tag: 'Concept', resource: 'paper',
    description: 'Signaling pairs through which cells of the microenvironment communicate, inferred from the expression of ligands and their receptors.',
  },
  // Bioinformatics
  {
    id: 'fe', kind: 'secondary', label: 'Functional enrichment', lines: ['Functional', 'enrichment'], tag: 'Method', resource: 'thesis',
    description: 'Interpretation of gene lists through pathways and gene sets, to connect expression changes to biological functions.',
  },
  {
    id: 'de', kind: 'secondary', label: 'Differential expression', lines: ['Differential', 'expression'], tag: 'Method', resource: 'bulkTutorial',
    description: 'Statistical comparison of gene expression between conditions or time points.',
  },
  {
    id: 'annot', kind: 'secondary', label: 'Cell-type annotation', lines: ['Cell-type', 'annotation'], tag: 'Method', resource: 'seuratTutorial',
    description: 'Assignment of cell identities to single-cell clusters, a prerequisite for studying each population of the microenvironment separately.',
  },
  // Transcriptomics
  {
    id: 'scrna', kind: 'secondary', label: 'scRNA-seq', lines: ['scRNA-seq'], tag: 'Method', resource: 'seuratTutorial',
    description: 'Single-cell RNA sequencing, used to resolve cellular heterogeneity and the states of individual cell populations.',
  },
  {
    id: 'integ', kind: 'secondary', label: 'Bulk and single-cell integration', lines: ['Bulk and', 'single-cell', 'integration'], tag: 'Method', resource: 'thesis',
    description: 'Connecting bulk and single-cell measurements so that information from one scale can inform the other.',
  },
  {
    id: 'bulk', kind: 'secondary', label: 'Bulk RNA-seq', lines: ['Bulk', 'RNA-seq'], tag: 'Method', resource: 'bulkTutorial',
    description: 'Gene expression measured over a population of cells, including time-course designs.',
  },
  {
    id: 'tstrans', kind: 'secondary', label: 'Time-series transcriptomics', lines: ['Time-series', 'transcrip-', 'tomics'], tag: 'Method', resource: 'paper',
    description: 'Gene expression measured at successive time points, which makes it possible to follow regulation as it unfolds rather than from a single snapshot.',
  },
  // Transcriptomics + Multi-omics
  {
    id: 'cite', kind: 'secondary', label: 'CITE-seq', lines: ['CITE-seq'], tag: 'Method', resource: 'thesis',
    description: 'Joint measurement of RNA and surface proteins in the same single cells, linking transcriptomic and protein-level information.',
  },
  // Multi-omics
  {
    id: 'mmint', kind: 'secondary', label: 'Multimodal integration', lines: ['Multimodal', 'integration'], tag: 'Method', resource: 'review',
    description: 'Combining measurements of different kinds, such as RNA and protein, into one representation of the same cells.',
  },
  // Multi-omics + Digital Twins + Graph Theory
  {
    id: 'mln', kind: 'secondary', label: 'Multilayer networks', lines: ['Multilayer', 'networks'], tag: 'Framework', resource: 'review',
    description: 'Networks whose layers represent different kinds of interactions or scales, used to connect molecular and cellular levels in one structure.',
  },
  // Digital Twins
  {
    id: 'psm', kind: 'secondary', label: 'Patient-specific models', lines: ['Patient-', 'specific', 'models'], tag: 'Perspective', resource: 'review',
    description: 'Models parameterized for an individual patient rather than a population average; a requirement for any future digital twin.',
  },
  {
    id: 'pred', kind: 'secondary', label: 'Predictive modeling', lines: ['Predictive', 'modeling'], tag: 'Approach', resource: 'review',
    description: 'Models that forecast how a system will respond, as opposed to only describing what was observed.',
  },
  {
    id: 'prec', kind: 'secondary', label: 'Precision oncology', lines: ['Precision', 'oncology'], tag: 'Perspective', resource: 'review',
    description: 'Tailoring treatment decisions to the individual patient; the clinical aim that motivates digital twins.',
  },
  // Graph Theory
  {
    id: 'bionet', kind: 'secondary', label: 'Biological networks', lines: ['Biological', 'networks'], tag: 'Concept', resource: 'thesis',
    description: 'Representations of genes, proteins or cells as nodes and their interactions as edges.',
  },
  // Gene Regulatory Networks
  {
    id: 'netinf', kind: 'secondary', label: 'Network inference', lines: ['Network', 'inference'], tag: 'Method', resource: 'paper',
    description: 'Reconstruction of regulatory interactions from expression data.',
  },
  {
    id: 'tfa', kind: 'secondary', label: 'Transcription factor activity inference', lines: ['TF activity', 'inference'], tag: 'Method', resource: 'paper',
    description: 'Estimating how active each transcription factor is from the expression of its target genes.',
  },
  {
    id: 'dyn', kind: 'secondary', label: 'dynGENIE3', lines: ['dynGENIE3'], tag: 'Tool', resource: 'paper',
    description: 'A tree-based method for inferring gene regulatory networks from time-series expression data.',
  },
  // Mathematical Modeling
  {
    id: 'tsmod', kind: 'secondary', label: 'Time-series modeling', lines: ['Time-series', 'modeling'], tag: 'Approach', resource: 'paper',
    description: 'Models that use the order and spacing of time points to describe how expression changes.',
  },
  {
    id: 'mech', kind: 'secondary', label: 'Mechanistic modeling', lines: ['Mechanistic', 'modeling'], tag: 'Approach', resource: 'chapter',
    description: 'Models that encode explicit hypotheses about how components regulate one another, complementing purely data-driven approaches.',
  },
  {
    id: 'pert', kind: 'secondary', label: 'Computational perturbation', lines: ['Comp.', 'perturbation'], tag: 'Approach', resource: 'thesis',
    description: 'Altering a model in silico, for example by changing a regulator, to explore how the system might respond.',
  },
  // Machine Learning
  {
    id: 'shap', kind: 'secondary', label: 'SHAP', lines: ['SHAP'], tag: 'Tool', resource: 'thesis',
    description: 'A method that attributes a model’s predictions to its input features, used to interpret which genes drive a prediction.',
  },
  {
    id: 'xgb', kind: 'secondary', label: 'XGBoost', lines: ['XGBoost'], tag: 'Tool', resource: 'thesis',
    description: 'Gradient-boosted decision trees, used for supervised prediction from molecular features.',
  },
  {
    id: 'dimred', kind: 'secondary', label: 'Dimensionality reduction', lines: ['Dim.', 'reduction'], tag: 'Method', resource: 'thesis',
    description: 'Projecting high-dimensional expression data into a few dimensions that retain its main structure.',
  },
  {
    id: 'latent', kind: 'secondary', label: 'Latent representation methods', lines: ['Latent', 'represent.', 'methods'], tag: 'Method', resource: 'thesis',
    description: 'Methods, including autoencoders, that learn compact representations of expression profiles in which samples and cells can be compared.',
  },
  {
    id: 'pheno', kind: 'secondary', label: 'Phenotype-to-cell-state mapping', lines: ['Phenotype-', 'to-cell-state', 'mapping'], tag: 'Method', resource: 'thesis',
    description: 'Learning a correspondence between observed phenotypes and the cell states that underlie them.',
  },
];

export const edges: [string, string][] = [
  // center → primary
  ['phd', 'cancer'], ['phd', 'cll'], ['phd', 'tme'], ['phd', 'bio'], ['phd', 'trans'], ['phd', 'multi'],
  ['phd', 'dt'], ['phd', 'graph'], ['phd', 'grn'], ['phd', 'math'], ['phd', 'ml'],

  // primary ↔ primary
  ['cancer', 'cll'], ['cancer', 'tme'], ['cll', 'tme'],
  ['bio', 'trans'], ['trans', 'multi'], ['trans', 'grn'],
  ['multi', 'dt'], ['dt', 'math'],
  ['grn', 'graph'], ['grn', 'math'], ['math', 'ml'],

  // primary → secondary
  ['cancer', 'states'], ['cancer', 'csb'],
  ['cll', 'patvar'], ['cll', 'nlc'],
  ['tme', 'nlc'], ['tme', 'ccc'], ['tme', 'lr'],
  ['bio', 'fe'], ['bio', 'de'], ['bio', 'annot'], ['bio', 'scrna'],
  ['trans', 'scrna'], ['trans', 'integ'], ['trans', 'bulk'], ['trans', 'tstrans'], ['trans', 'cite'],
  ['multi', 'cite'], ['multi', 'mmint'], ['multi', 'mln'],
  ['dt', 'mln'], ['dt', 'psm'], ['dt', 'pred'], ['dt', 'prec'],
  ['graph', 'mln'], ['graph', 'bionet'],
  ['grn', 'bionet'], ['grn', 'netinf'], ['grn', 'tfa'], ['grn', 'dyn'],
  ['math', 'tsmod'], ['math', 'mech'], ['math', 'pert'],
  ['ml', 'shap'], ['ml', 'xgb'], ['ml', 'dimred'], ['ml', 'latent'], ['ml', 'pheno'],

  // secondary ↔ secondary (neighbours on the outer ring)
  ['pheno', 'states'], ['ccc', 'lr'], ['annot', 'scrna'],
  ['scrna', 'integ'], ['integ', 'bulk'], ['cite', 'mmint'],
  ['dyn', 'tsmod'], ['shap', 'xgb'], ['dimred', 'latent'],
];

/** Ids directly connected to `id`, in edge order. */
export function relatedOf(id: string): string[] {
  const out: string[] = [];
  for (const [a, b] of edges) {
    if (a === id) out.push(b);
    else if (b === id) out.push(a);
  }
  return out;
}
