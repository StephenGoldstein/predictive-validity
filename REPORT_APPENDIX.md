# Appendix detail

<!-- Rendered by `python -m report` into REPORT_APPENDIX.md, the doc's "Appendix detail" tab. -->

## Definitions

What each cause of a stop, and each kind of evidence, means in the main tab.

### Why programs stop: causes and subcauses

Every stop has one cause; where a source gives more detail, one subcause from the cause's list, the first listed winning when more than one applies. A stop no source explains is described by what the drug and its sponsor did next.

| Cause | Subcause | Definition |
| :---- | :---- | :---- |
| **Efficacy or exposure (PK, dose, formulation)** |  | No or too little efficacy: futility, a missed primary endpoint, or efficacy not competitive with the standard of care; or a failure of exposure, pharmacokinetics, dose or formulation |
|  | Not engaged | Exposure or engagement too low, or another drug on the target worked |
|  | Engaged, no benefit | Target or mechanism wrong for the disease as tested |
|  | Trial design, population, endpoint | Trial design, population or endpoint, mechanism not in question |
|  | No engagement data | No human evidence of engagement either way |
| **Safety** |  | Adverse events, poor tolerability, a safety signal, or a clinical hold for safety |
|  | On-target toxicity | The text ties the harm to the drug's mechanism, to hitting its target |
|  | Off-target toxicity | The text ties the harm to the molecule rather than the target (off-target binding, metabolites, the formulation) |
|  | Animal toxicology finding | A toxicity finding in animal or laboratory studies stopped it, with no mechanism stated (a need for more preclinical work that names no toxicity is "not stated") |
|  | Harm in patients, mechanism not stated | Harm or a safety signal seen in people in a trial, named or not (liver injury, deaths, side effects patients would not tolerate, an unfavourable benefit-risk), with no mechanism stated |
|  | Other stated reason | The text gives a specific reason that none of the listed subcauses covers, each read broadly |
|  | Not stated | The text gives no more detail than the cause: 'strategic reasons', 'a change in strategy', 'business' or 'administrative reasons', or a safety concern without saying whether it was seen in people or animals |
| **Sponsor decision (portfolio, commercial, partner, acquisition, funding or closure)** |  | The sponsor chose to stop or could not go on: other programs put first, commercial or competitive reasons, a partner leaving, an acquisition or merger, or running out of money |
|  | Acquisition or merger | The sponsor was acquired or merged and the program was dropped |
|  | Funding or closure | The sponsor or the trial ran out of money (including a grant that ended), or the sponsor wound down, went bankrupt or closed |
|  | Partner exit or none found | A licensing or development partner ended the deal or handed the rights back, or the sponsor was looking for a partner to take it forward and none did |
|  | Replaced by a successor | Development moved to another formulation, dose form, combination or follow-on drug |
|  | Regulator asked for more trials | A regulator required further trials or data and the sponsor did not go on |
|  | Commercial or competitive | The market, pricing, reimbursement, a competing drug, a change in the standard of care or a change in the clinical landscape made it not worth pursuing |
|  | Portfolio prioritisation | The text says the sponsor chose to put its resources into other programs, areas or indications |
|  | Other stated reason | The text gives a specific reason that none of the listed subcauses covers, each read broadly |
|  | Not stated | The text gives no more detail than the cause: 'strategic reasons', 'a change in strategy', 'business' or 'administrative reasons', or a safety concern without saying whether it was seen in people or animals |
| **Operational (enrollment, sites, supply, regulatory)** |  | Running the trial failed: enrollment, sites or drug supply, COVID-19, a regulatory or procedural hold not about safety, or a trial redesigned or replaced |
|  | COVID-19 | The COVID-19 pandemic disrupted the trial |
|  | Regulatory hold on the trial | A regulatory or procedural requirement or hold, not about safety, stopped the trial itself |
|  | Trial redesigned or replaced | The trial was stopped to be redesigned or replaced by another trial of the same drug, or its design could not answer the question |
|  | Enrollment | Patients could not be recruited or retained fast enough |
|  | Sites or supply | Running the trial: sites, investigators or staff, drug supply, manufacturing for the trial, trial procedures or measurements, delays, or other logistics |
|  | Other stated reason | The text gives a specific reason that none of the listed subcauses covers, each read broadly |
|  | Not stated | The text gives no more detail than the cause: 'strategic reasons', 'a change in strategy', 'business' or 'administrative reasons', or a safety concern without saying whether it was seen in people or animals |
| **Positive readout, not yet advanced** |  | The trial met its primary endpoint and the program still did not move on in the disease |
|  | Regulator declined approval | A regulator (the FDA, the EMA, China's NMPA or another) declined to approve it |
|  | Acquisition or merger | The sponsor was acquired or merged and the program was dropped |
|  | Funding or closure | The sponsor or the trial ran out of money (including a grant that ended), or the sponsor wound down, went bankrupt or closed |
|  | Partner exit or none found | A licensing or development partner ended the deal or handed the rights back, or the sponsor was looking for a partner to take it forward and none did |
|  | Replaced by a successor | Development moved to another formulation, dose form, combination or follow-on drug |
|  | Regulator asked for more trials | A regulator required further trials or data and the sponsor did not go on |
|  | Commercial or competitive | The market, pricing, reimbursement, a competing drug, a change in the standard of care or a change in the clinical landscape made it not worth pursuing |
|  | Portfolio prioritisation | The text says the sponsor chose to put its resources into other programs, areas or indications |
|  | Approved outside the US | The drug was approved, or filed, outside the United States, and no other reason is given |
|  | Other stated reason | The text gives a specific reason that none of the listed subcauses covers, each read broadly |
|  | Not stated | The text gives no more detail than the cause: 'strategic reasons', 'a change in strategy', 'business' or 'administrative reasons', or a safety concern without saying whether it was seen in people or animals |
| **Unknown** |  | No source gives the cause or allows a reasoned inference; described instead by what the drug and its sponsor did next |
|  | Sponsor started no later trial | The sponsor started no registered trial more than 12 months after the stop |
|  | Drug approved in another disease | The drug has an FDA approval for another disease |
|  | Drug continued in other diseases | The drug went on in other diseases |
|  | Drug dropped, sponsor active | None of these: the drug went no further while its sponsor stayed active |
| **Did not actually stop** |  | Development went on under another registry, region, name or combination, or the FDA approved the drug for the disease |
| **Not a development program** |  | An academic study using an approved drug as a research tool, or a drug-interaction or dosing study |

### Kinds of evidence

Each program is scored for the evidence its targets had for its disease as of the year before it entered the phase.

| Evidence | What counts | Source and dating |
| :---- | :---- | :---- |
| **Human genetics** |  |  |
| Human genetics | Inherited variants link the target to the disease (GWAS, gene burden, Mendelian): the program's disease, a subtype of it or a disease at least 0.8 similar on MONDO (Lin) | Open Targets 26.09 (GWAS credible sets, gene burden tests, ClinVar, PanelApp, Orphanet, Gene2Phenotype, ClinGen, UniProt); each item dated by when it became known |
| Protein genetics | A variant that changes the level of the target's protein in blood (a cis-pQTL) colocalises with a GWAS signal of the program's disease, a subtype of it or a disease at least 0.8 similar on MONDO (Lin); the sign says which way changing the protein moves risk | Open Targets 26.09 colocalisation (coloc H4 at least 0.8) of plasma pQTLs (Sun 2018, INTERVAL; UKB-PPP 2023) with GWAS credible sets; each dated by the later of the two studies |
| Tumour genetics (oncology) | The gene is recurrently mutated in this cancer (oncology only) | COSMIC Cancer Gene Census, IntOGen and ClinVar somatic, through Open Targets |
| Curated pathway | A curated human pathway shows a mutation that causes the disease in people disrupting the target | Reactome's human pathways, through Open Targets |
| **In vitro and ex vivo** |  |  |
| Diseased tissue | The gene's RNA or protein level differs in diseased tissue: RNA by at least 2.1-fold in Expression Atlas, or the protein in patients' tissue in a published study (#154, descriptive) | Expression Atlas, through Open Targets (RNA, at least 2.1-fold); literature (#154) |
| Primary cells | Changing the target in primary human cells or tissue changes a disease feature, in a published study (#154, descriptive) | PubMed, Europe PMC, Firecrawl's research index and a web-search arm, screened by an LLM |
| Cell lines | Changing the target in an established cell line changes a disease feature: in knockout screens published before entry, cancer cell lines of the program's tumour type need the gene (oncology entries from 2015), or a published experiment shows it (#154, descriptive) | DepMap and earlier RNAi and CRISPR dependency screens, each line dated by its first public release; Project Score through Open Targets, 2019 at the earliest; literature (#154) |
| **Animals** |  |  |
| Mouse genetics | A genetic change in an animal links the target to the disease: the mutant shows the disease, or a knockout or transgene alters an animal model of it in a published study (#154, descriptive) | IMPC knockouts (dated by first data release) and MGI lines (dated by first paper), matched by PhenoDigm; literature (#154) |
| Animal model pharmacology | A non-genetic change to the target (drug, antibody, siRNA) alters an animal model of the disease, whatever the agent: published studies of the program's own drug and of any agent on the target (#154, descriptive) | PubMed, Europe PMC, Firecrawl's research index and a web-search arm, screened by an LLM |
| **Human** |  |  |
| Observational biomarker | The target or its product, measured in patients' blood, another fluid or by imaging, tracks the disease in an observational study, in a published study (#154, descriptive) | PubMed, Europe PMC, Firecrawl's research index and a web-search arm, screened by an LLM |
| Clinical observation | An effect seen in people that implicates the target, such as a side effect: the FAERS side effects of other drugs on the target, approved before entry and developed for no related disease, that are the program's disease or a very close one and were a signal in the reports received by the year before entry; and, shown beside it but not counted (#154, descriptive), a published observation in people | FAERS: the reactions Open Targets 26.09 finds significant for each drug (openFDA likelihood-ratio test), matched to MONDO by name, each dated by the first year its reports received by then gave a signal (openFDA receivedate; at least 3 reports, PRR at least 2, chi-squared at least 4); literature (#154) |
| Approved on the target | A drug on the target was approved before entry, banded by how close its disease is to the program's: the same or a very close disease (Lin at least 0.8, validated at entry), a related one (Lin 0.5 to 0.8), or only unrelated ones | Drugs@FDA approvals |
| **The drug** |  |  |
| Binding to the target measured before entry (about the drug) | The drug's binding or activity at its primary target was measured in laboratory assays before entry (small molecules) | ChEMBL 37, each measurement dated by the paper, patent or dataset that reported it |
| Pharmacokinetics or target engagement measured in healthy animals (about the drug) | A published study of the drug's pharmacokinetics, or of its effect on its target or pathway, in healthy animals (exploratory: the searches miss some of these studies) | PubMed abstracts and Firecrawl's research index, screened by an LLM |
| Drug shown to act on its target in people (about the drug) | A published study showing the drug acting on its target in people (exploratory) | PubMed abstracts, screened by an LLM |
| Molecule properties (about the drug) | Drug-like size and chemistry (no more than one Lipinski violation); for brain diseases, chemistry suited to entering the brain (TPSA under 90, weight under 450, at most 3 donors) | PubChem and ChEMBL computed properties |
| **Target safety risk** |  |  |
| Any standard safety flag (aggregate) | A property of the target, not evidence for the disease: people rarely carry broken copies of the gene (gnomAD LOEUF below 0.35), mice lacking it die before weaning, or most human cell types need it | gnomAD v4.1; Mammalian Phenotype ontology, through Open Targets; DepMap |

## Tables behind the figures

The numbers each figure in the main tab draws, with the columns the figures leave out.

### Phase transitions

| Transition | All programs (95% CI) | Developed in the US (95% CI) | BIO 2011–2020 |
| :---- | :---- | :---- | :---- |
| Phase 1 → Phase 2 | 57.7% (55.6–59.7), n=6,183 | 58.8% (56.3–61.3), n=3,913 | 52.0% |
| Phase 2 → Phase 3 | 31.5% (30.1–32.9), n=6,093 | 34.0% (32.3–35.8), n=3,990 | 28.9% |
| Phase 3 → Approval | 43.3% (40.3–46.0), n=1,992 | 57.1% (54.0–60.3), n=1,425 | 52.4% |
| **Phase 1 → Approval (LOA)** | **7.9%** (7.0–8.7) | **11.4%** (10.3–12.7) | **7.9%** (novel drugs 6.8%) |

### Why programs stop

Cause of each Phase 2 and 3 stop as registered and after tracing.

| Cause of the stop | As registered | After tracing: sourced | After tracing: sourced or likely |
| :---- | :---- | :---- | :---- |
| Efficacy or exposure (PK, dose, formulation) | 29% (1,611) | 41% (2,270) | 46% (2,512) |
| Safety | 1% (69) | 4% (204) | 4% (215) |
| Sponsor decision (portfolio, commercial, partner, acquisition, funding or closure) | 5% (270) | 12% (655) | 20% (1,114) |
| Operational (enrollment, sites, supply, regulatory) | 5% (286) | 6% (323) | 6% (343) |
| Positive readout, not yet advanced | 9% (521) | 17% (931) | 18% (965) |
| Unknown | 50% (2,729) | 15% (818) | 1% (47) |
| Did not actually stop | 0% (0) | 4% (229) | 4% (234) |
| Not a development program | 0% (0) | 1% (56) | 1% (56) |

### Why drugs that engaged their target failed, by disease

A stop where the drug engaged its target without benefit takes one failure mode, decided in order, and each mode falls under one of three groups: the target is not causal; the target is causal but the drug fell short, or the trial treated the wrong patients or at the wrong time; or it is unclear, because the trial could not answer or nothing settles it. The target is not causal when no drug on the target has worked in the disease while drugs on it worked elsewhere or were tried again, or when the program's sources judge the only attempt not causal. Next, a drug the program's sources judge inadequate fell short; this comes before wrong patients or wrong time, so each stop has one primary reason. When a drug on the target worked only in a disease the ontology rates as related, a reading of the two diseases decides whether the success was in a subgroup of this one (wrong patients), a stage of it (wrong time) or a different disease (not causal); of the headline stops it read, nearly all were a different disease. A success in this disease only in biomarker-selected trials, when this program did not select, is wrong patients. Where another drug on the target worked in this disease and the program's sources judge the target not causal or cannot tell, a reading compares that success with the program: when it was in a different disease than the ontology suggests, or does not show the target works (the other drug acted through another target, a combination partner carried it, or later trials contradicted it), the program's own verdict stands; otherwise the comparison gives wrong patients, wrong time, a drug that fell short or a trial that could not answer. A drug with no single molecular target takes the verdict on its mechanism. Otherwise the verdict read from the program's sources decides: wrong patients, wrong stage or timing, or trial inadequate. Everything else is unresolved. A not-causal call rests on the stop's own evidence when its sources judge the target not causal, and otherwise on the target's later record alone.

By disease area, each failure mode as a share of the area's stops.

| Disease area | Stops | Target not causal | Causal: drug fell short | Causal: wrong patients | Causal: wrong time | Unclear: trial couldn't answer | Unclear: unresolved |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| All areas | 1,148 | 74% | 7% | 6% | 1% | 8% | 3% |
| Oncology | 350 | 69% | 9% | 12% | 1% | 4% | 3% |
| Autoimmune | 132 | 79% | 5% | 5% | 0% | 10% | 2% |
| Neurology | 129 | 78% | 5% | 6% | 2% | 6% | 3% |
| Other | 129 | 87% | 1% | 1% | 0% | 7% | 5% |
| Respiratory | 81 | 79% | 2% | 4% | 0% | 12% | 2% |
| Psychiatry | 63 | 75% | 3% | 2% | 0% | 17% | 3% |
| Cardiovascular | 58 | 72% | 3% | 5% | 3% | 10% | 5% |
| Infectious disease | 46 | 37% | 22% | 2% | 13% | 20% | 7% |
| Gastroenterology | 38 | 76% | 5% | 3% | 3% | 11% | 3% |
| Ophthalmology | 38 | 76% | 5% | 3% | 3% | 11% | 3% |
| Endocrine | 29 | 52% | 28% | 7% | 0% | 10% | 3% |
| Metabolic | 20 | 80% | 0% | 10% | 0% | 10% | 0% |
| Allergy | 14 | 86% | 7% | 0% | 0% | 0% | 7% |
| Urology | 11 | 82% | 0% | 9% | 0% | 9% | 0% |
| Hematology | 10 | 60% | 20% | 0% | 0% | 0% | 20% |

Every disease with at least ten such stops, by group and then by failure mode.

| Disease | Area | Stops | Target not causal | Target causal | Unclear | Causal: drug fell short | Causal: wrong patients | Causal: wrong time | Unclear: trial couldn't answer | Unclear: unresolved |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| No disease term (symptom or procedure) | Other | 49 | 92% | 0% | 8% | 0% | 0% | 0% | 4% | 4% |
| Non-small cell lung carcinoma | Oncology | 40 | 75% | 18% | 8% | 2% | 12% | 2% | 5% | 2% |
| Rheumatoid arthritis | Autoimmune | 32 | 75% | 9% | 16% | 6% | 3% | 0% | 12% | 3% |
| Asthma | Respiratory | 30 | 83% | 7% | 10% | 3% | 3% | 0% | 7% | 3% |
| Alzheimer disease | Neurology | 27 | 78% | 15% | 7% | 4% | 11% | 0% | 4% | 4% |
| Colorectal cancer | Oncology | 24 | 58% | 29% | 12% | 8% | 21% | 0% | 12% | 0% |
| Ovarian cancer | Oncology | 22 | 64% | 23% | 14% | 14% | 9% | 0% | 5% | 9% |
| Breast cancer | Oncology | 19 | 68% | 32% | 0% | 5% | 26% | 0% | 0% | 0% |
| Ulcerative colitis | Autoimmune | 18 | 67% | 17% | 17% | 11% | 6% | 0% | 17% | 0% |
| Malignant pancreatic neoplasm | Oncology | 17 | 76% | 12% | 12% | 0% | 12% | 0% | 0% | 12% |
| Hepatocellular carcinoma | Oncology | 17 | 59% | 35% | 6% | 18% | 18% | 0% | 6% | 0% |
| Atopic eczema | Other | 15 | 93% | 0% | 7% | 0% | 0% | 0% | 0% | 7% |
| Prostate cancer | Oncology | 15 | 80% | 20% | 0% | 20% | 0% | 0% | 0% | 0% |
| Schizophrenia | Psychiatry | 14 | 100% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| Type 2 diabetes mellitus | Endocrine | 14 | 36% | 36% | 29% | 21% | 14% | 0% | 21% | 7% |
| Chronic obstructive pulmonary disease | Respiratory | 14 | 86% | 7% | 7% | 0% | 7% | 0% | 7% | 0% |
| Acute myeloid leukemia | Oncology | 13 | 77% | 15% | 8% | 8% | 8% | 0% | 8% | 0% |
| Small cell lung carcinoma | Oncology | 13 | 92% | 8% | 0% | 0% | 8% | 0% | 0% | 0% |
| Systemic lupus erythematosus | Autoimmune | 12 | 58% | 25% | 17% | 0% | 25% | 0% | 17% | 0% |
| Plasma cell myeloma | Oncology | 12 | 75% | 25% | 0% | 17% | 8% | 0% | 0% | 0% |
| Major depressive disorder | Psychiatry | 12 | 50% | 17% | 33% | 8% | 8% | 0% | 17% | 17% |
| Idiopathic pulmonary fibrosis | Respiratory | 11 | 91% | 0% | 9% | 0% | 0% | 0% | 0% | 9% |
| Crohn disease | Autoimmune | 10 | 70% | 10% | 20% | 10% | 0% | 0% | 20% | 0% |
| Diffuse large B-cell lymphoma | Oncology | 10 | 70% | 20% | 10% | 20% | 0% | 0% | 10% | 0% |

### Why efficacy failed

Efficacy and exposure stops by what the evidence shows about target engagement, by phase.

| What the evidence shows | Phase 2 | Phase 3 | Phase 2 and 3 | Outside oncology |
| :---- | :---- | :---- | :---- | :---- |
| Not engaged: exposure or engagement too low, or another drug on the target worked | 11% (200) | 10% (52) | 11% (252) | 10% (168) |
| Engaged, no benefit: target or mechanism wrong for the disease as tested | 47% (817) | 50% (248) | 48% (1,065) | 45% (745) |
| Trial design, population or endpoint, mechanism not in question | 6% (102) | 9% (47) | 7% (149) | 8% (129) |
| No engagement data: no human evidence of engagement either way | 36% (625) | 30% (149) | 35% (774) | 37% (623) |
| **Not engaged, of failures whose mechanism was tested** | **20%** (17–22) | **17%** (13–22) | **19%** (17–22) | **18%** (16–21) |
| Programs (entities) | 1,745 (1,348) | 496 (433) | 2,241 (1,658) | 1,666 (1,310) |

### By disease area and modality

| Disease area | All programs, LOA (95% CI) | Entities | Developed in the US, LOA (95% CI) | BIO 2011–2020 |
| :---- | :---- | :---- | :---- | :---- |
| Hematology | 24.5% (18.0–31.7) | 231 | 30.7% (21.4–40.3) | 23.9% |
| Oncology | 13.7% (11.1–16.5) | 1,810 | 16.0% (12.7–19.8) | 5.3% |
| Metabolic | 13.6% (8.9–18.8) | 266 | 20.5% (13.0–28.1) | 15.5% |
| Allergy | 11.4% (5.5–18.0) | 127 | 18.9% (8.5–31.5) | 10.3% |
| Infectious disease | 10.5% (8.2–13.4) | 640 | 19.3% (15.1–23.6) | 13.2% |
| Autoimmune | 9.6% (6.8–12.9) | 507 | 12.2% (8.3–16.1) | 10.7% |
| Neurology | 8.9% (6.8–11.0) | 750 | 12.5% (9.5–15.4) | 5.9% |
| Endocrine | 8.8% (5.5–12.4) | 319 | 15.4% (9.6–21.9) | 6.6% |
| Psychiatry | 7.9% (4.8–11.3) | 309 | 10.3% (6.1–14.5) | 7.3% |
| Ophthalmology | 7.2% (4.5–10.3) | 319 | 7.9% (4.7–11.4) | 11.9% |
| Respiratory | 6.6% (3.8–9.4) | 347 | 11.7% (6.9–16.9) | 7.5% |
| Other | 6.0% (4.2–8.0) | 730 | 11.1% (8.1–14.6) | 13.0% |
| Cardiovascular | 4.7% (2.5–7.5) | 312 | 7.8% (4.1–12.3) | 4.8% |
| Gastroenterology | 3.6% (1.7–5.8) | 315 | 8.6% (4.6–13.1) | 8.3% |
| Urology | 3.4% (0.7–7.3) | 78 | – | 3.6% |

| Modality | All programs, LOA (95% CI) | Entities | Developed in the US, LOA (95% CI) | BIO 2011–2020 |
| :---- | :---- | :---- | :---- | :---- |
| Monoclonal antibody | 16.1% (12.3–20.4) | 837 | 18.2% (13.5–22.9) | 12.1% |
| Antibody–drug conjugate | 12.4% (6.1–19.8) | 149 | 12.4% (5.7–20.1) | 10.8% |
| Protein | 9.1% (6.5–12.1) | 464 | 11.6% (8.0–15.7) | 9.4% |
| Small molecule | 7.5% (6.6–8.5) | 4,099 | 10.8% (9.5–12.2) | 7.5% |
| Gene therapy | 6.8% (2.7–11.8) | 149 | 8.1% (3.4–14.5) | 10.0% |
| Peptide | 5.2% (2.8–8.4) | 274 | 8.0% (4.3–12.8) | 8.0% |
| Antisense oligonucleotide | 4.0% (1.0–9.0) | 91 | 5.5% (1.5–12.4) | 5.2% |
| Cell therapy (incl. CAR-T) | 4.0% (1.8–7.1) | 359 | 8.3% (3.4–15.0) | – |
| Microbiome or live biotherapeutic | 1.0% (0.0–5.3) | 47 | – | – |
| Other | 0.7% (0.2–1.4) | 274 | 1.7% (0.3–4.3) | – |

### Evidence by kind

Every kind of evidence on US-developed programs, section by section: the kind, the values of its facts, and the lines derived from them, such as evidence agreeing with the drug's direction. The main tab's evidence chart draws each kind and the values of one of its facts.

| Evidence | Entries with it / known | Targets | Relative success to approval (95% CI) | Advancing from Phase 2, adjusted RR | Same, biomarker enrolment held fixed | Stop, adjusted RR |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| **Human genetics** |  |  |  |  |  |  |
| Human genetics: inherited variants link the target to the disease | 919 / 7,654 | 287 | 2.50 (1.95–3.21) | 1.79 (1.45–2.22) | 1.74 (1.40–2.17) | 0.65 (0.49–0.86) |
| · Rare variants only | 677 / 7,654 | 211 | 2.67 (2.03–3.43) | 2.04 (1.63–2.54) | 1.98 (1.57–2.50) | 0.47 (0.32–0.69) |
| · Common variants only (genome-wide association studies) | 194 / 7,654 | 74 | 1.76 (1.06–2.62) | 1.38 (0.90–2.12) | 1.40 (0.92–2.12) | 0.98 (0.65–1.47) |
| · Both rare and common variants | 48 / 7,654 | 24 | Too rare to estimate | – | – | – |
| · How strong the strongest inherited-variant evidence is (exploratory) | 516 / 7,654 | 179 | 2.96 (2.35–3.80) | 1.92 (1.49–2.47) | 1.84 (1.43–2.37) | 0.56 (0.39–0.81) |
| · Rare inherited variants, including single-gene disease (derived) | 725 / 7,654 | 226 | 2.57 (1.97–3.34) | 1.87 (1.49–2.35) | 1.81 (1.43–2.29) | 0.55 (0.38–0.78) |
| · Common variants (genome-wide association studies) (derived) | 242 / 7,654 | 94 | 1.62 (1.05–2.32) | 1.12 (0.72–1.74) | 1.13 (0.73–1.74) | 1.09 (0.78–1.53) |
| · Genetics agrees with the drug's direction (derived) | 449 / 7,654 | 149 | 2.53 (1.95–3.31) | 1.79 (1.34–2.39) | 1.72 (1.28–2.31) | 0.52 (0.32–0.83) |
| Protein genetics: variants that change the target's protein level change disease risk | 2 / 7,654 | 2 | Too rare to estimate | – | – | – |
| · Higher protein raises risk | 2 / 7,654 | 2 | Too rare to estimate | – | – | – |
| · Higher protein lowers risk | 0 / 7,654 | 0 | Too rare to estimate | – | – | – |
| · Both, in different studies or diseases | 0 / 7,654 | 0 | Too rare to estimate | – | – | – |
| · A cis-pQTL of the target's protein colocalises with a disease GWAS signal, on today's data (hindsight) | 101 / 7,654 | 36 | – | 1.01 (0.44–2.29) | 1.03 (0.44–2.39) | 1.07 (0.67–1.72) |
| · Protein genetics agrees with the drug's direction (derived) | 2 / 7,654 | 2 | Too rare to estimate | – | – | – |
| Tumour genetics (oncology): the gene is recurrently mutated in this cancer | 1,108 / 3,723 | 165 | 2.02 (1.16–3.45) | 1.56 (1.10–2.22) | 1.47 (1.03–2.10) | 0.83 (0.62–1.13) |
| · Activating | 776 / 3,723 | 112 | 1.74 (1.04–2.93) | 1.42 (1.01–1.99) | 1.34 (0.95–1.89) | 0.81 (0.58–1.13) |
| · Inactivating | 47 / 3,723 | 13 | Too rare to estimate | – | – | – |
| · Both | 51 / 3,723 | 23 | Too rare to estimate | – | – | – |
| · Mutated, effect unknown | 234 / 3,723 | 49 | 2.11 (0.53–3.70) | 1.88 (1.26–2.81) | 1.82 (1.24–2.68) | 0.75 (0.45–1.25) |
| · The mutation's effect matches the drug's action (derived) | 778 / 3,723 | 111 | 1.75 (1.02–2.97) | 1.43 (1.02–2.00) | 1.33 (0.94–1.87) | 0.85 (0.60–1.20) |
| Curated pathway: a mutation that causes the disease in people disrupts the target's pathway | 200 / 7,654 | 57 | 1.82 (0.90–2.73) | 1.23 (0.85–1.79) | 1.15 (0.79–1.66) | 0.70 (0.35–1.43) |
| **In vitro and ex vivo** |  |  |  |  |  |  |
| Diseased tissue: the gene's level differs in diseased tissue | 942 / 7,654 | 330 | 0.95 (0.65–1.28) | 0.94 (0.66–1.32) | 0.89 (0.63–1.24) | 1.22 (0.99–1.51) |
| · Higher in disease (in at least one comparison) | 564 / 7,654 | 234 | 0.62 (0.34–0.97) | 0.74 (0.47–1.16) | 0.71 (0.46–1.12) | 1.44 (1.14–1.81) |
| · Lower in disease only | 378 / 7,654 | 148 | 1.59 (0.96–2.24) | 1.23 (0.80–1.88) | 1.16 (0.76–1.75) | 0.90 (0.66–1.24) |
| · The target's protein differs in patients' diseased tissue (exploratory) | 3,848 / 6,424 | 882 | 1.35 (1.09–1.66) | 1.09 (0.92–1.30) | 1.06 (0.90–1.26) | 0.93 (0.81–1.05) |
| · Target more active in disease, and the drug blocks it (derived) | 436 / 7,654 | 163 | 0.68 (0.35–1.09) | 0.81 (0.49–1.33) | 0.79 (0.48–1.28) | 1.39 (1.06–1.81) |
| Primary cells: changing the target in primary human cells or tissue changes a disease feature | 2,944 / 6,424 | 740 | 1.57 (1.29–1.87) | 1.39 (1.16–1.66) | 1.37 (1.14–1.63) | 0.72 (0.63–0.83) |
| · Changing the target in primary human cells or tissue changes a disease feature (exploratory) | 2,944 / 6,424 | 740 | 1.57 (1.29–1.87) | 1.39 (1.16–1.66) | 1.37 (1.14–1.63) | 0.72 (0.63–0.83) |
| Cell lines: changing the target in an established cell line changes a disease feature | 235 / 1,837 | 62 | 0.46 (0.12–1.19) | 0.53 (0.24–1.20) | 0.55 (0.24–1.23) | 0.60 (0.31–1.16) |
| · A published experiment: changing the target in an established cell line changes a disease feature (exploratory) | 3,602 / 6,424 | 859 | 1.22 (0.98–1.53) | 0.99 (0.83–1.19) | 0.97 (0.81–1.16) | 0.82 (0.71–0.95) |
| · A genome-wide knockout screen ranks the target for this cancer, on today's data (hindsight) | 386 / 7,654 | 100 | 1.94 (1.21–2.79) | 1.68 (1.19–2.37) | 1.57 (1.10–2.23) | 0.97 (0.69–1.36) |
| · Cancer cells of this type need the gene to grow (dependency screens) (derived) | 235 / 1,837 | 62 | 0.46 (0.12–1.19) | 0.53 (0.24–1.20) | 0.55 (0.24–1.23) | 0.60 (0.31–1.16) |
| · Gene-knockout screens in human cells (Project Score) (derived) | 0 / 7,654 | 0 | Too rare to estimate | – | – | – |
| **Animals** |  |  |  |  |  |  |
| Mouse genetics: mice with the gene altered show the disease | 1,580 / 7,654 | 469 | 1.45 (1.12–1.88) | 1.40 (1.14–1.72) | 1.38 (1.13–1.69) | 0.83 (0.69–0.99) |
| · Closely | 924 / 7,654 | 323 | 1.50 (1.14–1.91) | 1.45 (1.18–1.79) | 1.43 (1.16–1.77) | 0.75 (0.61–0.94) |
| · Loosely | 656 / 7,654 | 250 | 1.23 (0.85–1.68) | 1.12 (0.82–1.54) | 1.11 (0.82–1.50) | 0.98 (0.78–1.25) |
| · A knockout or transgene of the target alters an animal model of the disease (exploratory) | 2,629 / 6,424 | 742 | 1.31 (1.03–1.69) | 1.26 (1.05–1.52) | 1.23 (1.03–1.48) | 0.87 (0.77–1.00) |
| · Mutant mice from published studies (MGI) (derived) | 1,572 / 7,654 | 465 | 1.45 (1.12–1.88) | 1.40 (1.14–1.71) | 1.38 (1.13–1.68) | 0.83 (0.69–0.99) |
| · Mouse knockout from a large-scale screen (IMPC) (derived) | 46 / 7,654 | 16 | Too rare to estimate | – | – | – |
| · Mouse genetics agrees with the drug's direction (derived) | 507 / 7,654 | 186 | 1.82 (1.36–2.36) | 1.43 (1.09–1.88) | 1.41 (1.08–1.85) | 0.59 (0.43–0.80) |
| Animal model pharmacology: a non-genetic change to the target alters a disease model | 4,798 / 9,068 | 1,540 | 0.74 (0.61–0.91) | 0.85 (0.73–0.99) | 0.85 (0.73–0.99) | 0.94 (0.84–1.05) |
| · A published study: any agent acting on the target (the program's drugs included) alters an animal model of the disease (exploratory) | 4,756 / 6,424 | 1,057 | 1.14 (0.93–1.45) | 1.13 (0.93–1.38) | 1.11 (0.92–1.35) | 0.95 (0.83–1.09) |
| · An agent other than the program's drugs alters an animal model of the disease (the registered L2's exposure) (exploratory) | 4,558 / 6,424 | 1,026 | 1.20 (0.97–1.50) | 1.19 (0.98–1.45) | 1.17 (0.96–1.42) | 0.89 (0.78–1.01) |
| **Human** |  |  |  |  |  |  |
| Observational biomarker: the target or its product, measured in blood, another fluid or by imaging, tracks the disease | 2,749 / 6,424 | 703 | 1.53 (1.27–1.86) | 1.31 (1.09–1.58) | 1.28 (1.06–1.55) | 0.87 (0.76–0.99) |
| · The target or its product, measured in patients' blood, another fluid or by imaging, tracks the disease (exploratory) | 2,749 / 6,424 | 703 | 1.53 (1.27–1.86) | 1.31 (1.09–1.58) | 1.28 (1.06–1.55) | 0.87 (0.76–0.99) |
| Clinical observation: an effect seen in people implicates the target, such as a side effect | 188 / 1,961 | 61 | 1.96 (1.21–3.10) | 1.83 (1.20–2.80) | 1.90 (1.23–2.94) | 0.67 (0.44–1.01) |
| · Lowering it: a drug that blocks the target | 58 / 1,961 | 33 | Too rare to estimate | – | – | – |
| · Raising it: a drug that activates it | 124 / 1,961 | 28 | 2.15 (1.12–3.82) | 1.51 (0.89–2.54) | 1.58 (0.89–2.81) | 0.58 (0.33–1.03) |
| · Both | 4 / 1,961 | 3 | Too rare to estimate | – | – | – |
| · A drug of unclear action | 2 / 1,961 | 2 | Too rare to estimate | – | – | – |
| · Another drug on the target has the disease as a significant side effect, on today's FAERS (hindsight) | 294 / 7,654 | 88 | 1.38 (0.91–1.97) | 1.49 (1.01–2.20) | 1.50 (1.02–2.20) | 0.76 (0.55–1.03) |
| · A published observation in people implicates the target, such as a side effect (exploratory) | 2,528 / 6,424 | 651 | 1.87 (1.50–2.37) | 1.59 (1.32–1.92) | 1.56 (1.29–1.89) | 0.71 (0.61–0.82) |
| · A side effect argues for the drug's direction (derived) | 51 / 1,961 | 15 | Too rare to estimate | – | – | – |
| Approved on the target: a drug on the target was approved before entry, for this disease or another | 4,436 / 7,654 | 614 | 1.44 (1.15–1.87) | 1.38 (1.14–1.67) | 1.37 (1.14–1.66) | 0.75 (0.65–0.87) |
| · This disease or a very close one (Lin at least 0.8): validated at entry | 1,436 / 7,654 | 361 | 2.03 (1.68–2.47) | 1.90 (1.59–2.28) | 1.88 (1.57–2.25) | 0.61 (0.51–0.75) |
| · A related disease (Lin 0.5 to 0.8) | 989 / 7,654 | 248 | 1.24 (0.89–1.65) | 1.17 (0.93–1.49) | 1.17 (0.93–1.49) | 0.77 (0.63–0.95) |
| · Only unrelated diseases | 2,011 / 7,654 | 431 | 0.70 (0.54–0.90) | 0.70 (0.56–0.87) | 0.70 (0.56–0.87) | 1.17 (1.01–1.35) |
| · A drug on the target approved for another disease (related or unrelated; the earlier_drug_other_disease origin) (derived) | 3,000 / 7,654 | 501 | 0.82 (0.65–1.02) | 0.80 (0.66–0.96) | 0.80 (0.66–0.97) | 1.04 (0.90–1.19) |
| · A drug on the target approved for a related disease, Lin at least 0.5 (B1) (derived) | 2,425 / 7,654 | 448 | 1.91 (1.52–2.38) | 1.78 (1.51–2.11) | 1.76 (1.49–2.09) | 0.62 (0.53–0.73) |
| **The drug** |  |  |  |  |  |  |
| Binding to the target measured before entry | 1,720 / 6,228 | 417 | 1.37 (0.99–1.79) | 1.03 (0.80–1.32) | 1.02 (0.79–1.31) | 1.07 (0.90–1.27) |
| · 10 nM or better | 1,078 / 6,228 | 264 | 1.87 (1.27–2.60) | 1.22 (0.93–1.61) | 1.19 (0.90–1.58) | 0.98 (0.80–1.20) |
| · 10 to 100 nM | 370 / 6,228 | 136 | 0.62 (0.37–1.04) | 0.74 (0.49–1.12) | 0.73 (0.48–1.12) | 1.37 (1.08–1.74) |
| · Weaker than 100 nM | 272 / 6,228 | 92 | 0.80 (0.44–1.27) | 0.87 (0.57–1.33) | 0.90 (0.59–1.38) | 0.86 (0.59–1.25) |
| · Drug's effect measured in living cells | 387 / 6,228 | 107 | 1.05 (0.62–1.75) | 1.00 (0.67–1.47) | 1.00 (0.68–1.48) | 1.12 (0.85–1.48) |
| · Drug binds its target strongly (100 nM or better) (derived) | 1,448 / 6,228 | 360 | 1.47 (1.04–1.99) | 1.08 (0.83–1.41) | 1.06 (0.80–1.38) | 1.11 (0.93–1.33) |
| · Drug binds its target 10× more strongly than other proteins tested (derived) | 620 / 1,171 | 165 | 1.34 (0.73–2.43) | 1.00 (0.66–1.50) | 1.00 (0.66–1.50) | 0.96 (0.68–1.36) |
| · The drug binds another protein within 10-fold of its target (derived) | 551 / 1,171 | 156 | 0.75 (0.41–1.37) | 1.00 (0.67–1.51) | 1.00 (0.67–1.50) | 1.04 (0.73–1.46) |
| Pharmacokinetics or target engagement measured in healthy animals | 5,529 / 10,111 | 1,914 | 0.65 (0.55–0.78) | 0.81 (0.69–0.95) | 0.82 (0.69–0.96) | 0.93 (0.82–1.05) |
| Drug shown to act on its target in people | 2,278 / 5,809 | 866 | 1.07 (0.90–1.28) | 1.16 (0.96–1.39) | 1.16 (0.97–1.40) | 0.97 (0.85–1.10) |
| Molecule properties: drug-like, or suited to the brain | 4,768 / 5,655 | 1,271 | 0.98 (0.73–1.37) | 0.90 (0.68–1.17) | 0.89 (0.68–1.17) | 0.89 (0.74–1.08) |
| · Drug-like size and chemistry | 4,768 / 5,655 | 1,271 | 0.98 (0.73–1.37) | 0.90 (0.68–1.17) | 0.89 (0.68–1.17) | 0.89 (0.74–1.08) |
| · Chemistry suited to entering the brain | 557 / 823 | 194 | 0.88 (0.50–1.74) | 1.45 (0.78–2.68) | 1.42 (0.77–2.63) | 0.89 (0.69–1.15) |
| **Target safety risk** |  |  |  |  |  |  |
| Any standard safety flag (aggregate): people rarely carry broken copies of the gene, mice lacking it die before weaning, or most cell types need it | 4,154 / 7,654 | 640 | 0.97 (0.70–1.33) | 1.11 (0.90–1.36) | 1.10 (0.89–1.35) | 1.03 (0.54–1.97) (safety) |
| · People rarely carry broken copies of the gene (gnomAD LOEUF below 0.35; today's data) | 1,693 / 7,654 | 243 | 0.83 (0.59–1.16) | 0.98 (0.77–1.26) | 0.99 (0.78–1.27) | 0.61 (0.23–1.59) (safety) |
| · Mice lacking the gene die before weaning: as embryos, at birth or as pups (today's data) | 3,842 / 7,654 | 594 | 0.97 (0.71–1.33) | 1.08 (0.88–1.32) | 1.07 (0.87–1.31) | 1.17 (0.63–2.19) (safety) |
| · Most human cell types need the gene (DepMap common essential) | 0 / 7,654 | 0 | Too rare to estimate | – | – | – |
| · Mutant mice show any abnormality in a vital organ system: heart and blood vessels, liver, blood, immune or nervous system (today's data) (exploratory) | 6,782 / 7,654 | 1,104 | 1.47 (0.97–2.36) | 1.14 (0.87–1.50) | 1.13 (0.87–1.49) | 2.06 (0.72–5.88) (safety) |
| · An earlier drug on the same target stopped for safety (exploratory) | 1,233 / 6,014 | 259 | 0.85 (0.60–1.21) | 1.05 (0.85–1.31) | 1.06 (0.85–1.32) | 1.13 (0.40–3.22) (safety) |
| · Most human cell types need the gene, on today's list (hindsight) | 690 / 7,654 | 102 | 0.43 (0.20–0.76) | 0.64 (0.42–0.98) | 0.64 (0.42–0.98) | 0.88 (0.27–2.89) (safety) |
| **Adjustment** |  |  |  |  |  |  |
| Trial enrolled patients selected by a biomarker | 1,907 / 10,206 | 834 | 1.73 (1.32–2.23) | 1.26 (1.05–1.51) | – | 0.93 (0.78–1.10) |

### Relative success, all programs

| Evidence line | Programs with it | LOA with / without | Relative success (95% CI) |
| :---- | :---- | :---- | :---- |
| Rare inherited variants, including single-gene disease | 726 | 26.8% / 9.5% | 2.82 (2.09–3.63) |
| Human genetics: inherited variants link the target to the disease | 939 | 25.3% / 9.3% | 2.72 (2.06–3.52) |
| Curated pathway: a mutation that causes the disease in people disrupts the target's pathway | 201 | 22.6% / 10.6% | 2.14 (1.14–3.16) |
| Tumour genetics (oncology): the gene is recurrently mutated in this cancer | 1,203 | 22.4% / 11.3% | 1.98 (1.18–3.64) |
| Common variants (genome-wide association studies) | 270 | 18.7% / 10.7% | 1.75 (1.14–2.55) |
| Mouse genetics: mice with the gene altered show the disease | 1,744 | 14.5% / 9.9% | 1.47 (1.10–1.94) |
| Diseased tissue: the gene's level differs in diseased tissue | 1,080 | 11.8% / 10.8% | 1.09 (0.76–1.50) |
| **Safety risk of the target** (not specific to the disease) |  |  |  |
| People rarely carry broken copies of the gene (gnomAD LOEUF below 0.35; today's data) | 1,879 | 9.7% / 11.2% | 0.86 (0.59–1.25) |
| **The molecule** (assays of the drug itself, not evidence for the disease) |  |  |  |
| 10 nM or better | 1,199 | 13.7% / 7.9% | 1.74 (1.17–2.39) |
| Drug binds its target strongly (100 nM or better) | 1,656 | 11.5% / 8.0% | 1.44 (1.04–1.92) |
| Binding to the target measured before entry | 1,977 | 10.4% / 8.0% | 1.29 (0.98–1.68) |
| Drug binds its target 10× more strongly than other proteins tested | 717 | 11.8% / 9.5% | 1.25 (0.67–2.24) |
| Drug's effect measured in living cells | 470 | 6.9% / 9.2% | 0.76 (0.46–1.22) |

### Genetic dose–response

| Human genetic support before entry | Programs | Targets | LOA (95% CI) |
| :---- | :---- | :---- | :---- |
| None | 7,872 | 1,265 | 9.3% (7.5–11.4) |
| Supported, none of it strong | 425 | 202 | 18.5% (11.0–25.9) |
| Strong: a gene burden test, GWAS locus-to-gene at least 0.8, or a curated or multi-submitter Mendelian record | 528 | 246 | 30.3% (24.5–35.7) |

### Relative success by disease area

| Evidence line | Oncology | Immunology and inflammation | Other | Neuroscience | Cardiometabolic and endocrine | Hematology | Differs between groups, Phase 2 (p) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Human genetics: inherited variants link the target to the disease | 2.02 (1.13–3.41), n=330 | 1.54 (0.67–2.51), n=143 | –, n=94 | 2.65 (1.30–4.51), n=124 | 3.32 (2.07–5.77), n=167 | –, n=81 | 0.66 (6 groups) |
| Common variants (genome-wide association studies) | –, n=72 | –, n=83 | –, n=47 | –, n=29 | –, n=39 | –, n=0 | 0.97 (4 groups) |
| Rare inherited variants, including single-gene disease | 2.15 (1.15–3.61), n=269 | –, n=63 | –, n=56 | 2.56 (1.18–4.32), n=109 | 3.28 (2.01–5.56), n=148 | –, n=81 | 0.56 (6 groups) |
| Tumour genetics (oncology): the gene is recurrently mutated in this cancer | 1.98 (1.18–3.64), n=1,203 | –, n=0 | –, n=0 | –, n=0 | –, n=0 | –, n=0 | – |
| Mouse genetics: mice with the gene altered show the disease | 1.09 (0.63–1.79), n=497 | 1.58 (0.94–2.47), n=254 | 1.22 (0.48–2.35), n=191 | 1.87 (1.12–3.11), n=277 | 1.54 (0.97–2.67), n=418 | 1.55 (0.87–3.83), n=107 | 0.73 (6 groups) |
| Diseased tissue: the gene's level differs in diseased tissue | 1.02 (0.62–1.62), n=790 | 0.44 (0.08–0.90), n=172 | –, n=35 | –, n=73 | –, n=10 | –, n=0 | 0.01 (4 groups) |
| Drug binds its target strongly (100 nM or better) | 1.04 (0.61–1.63), n=879 | 2.30 (1.20–4.03), n=192 | 2.22 (1.21–4.11), n=212 | 0.92 (0.44–1.65), n=227 | 1.77 (0.78–3.55), n=129 | –, n=17 | 0.22 (5 groups) |

### What each line adds once the others are known

| Evidence | Phase 1 → 2 | Phase 2 → 3 | Phase 3 → approval |
| :---- | :---- | :---- | :---- |
| Common variants (genome-wide association studies) | 1.06 (0.95–1.18) | 1.15 (0.89–1.49) | 1.10 (0.81–1.48) |
| Rare inherited variants, including single-gene disease | 1.06 (0.96–1.16) | 1.50 (1.28–1.75) | 1.36 (1.14–1.64) |
| Tumour genetics (oncology): the gene is recurrently mutated in this cancer | 1.11 (1.00–1.24) | 1.32 (1.05–1.66) | 1.10 (0.87–1.40) |
| Mouse genetics: mice with the gene altered show the disease | 0.98 (0.92–1.04) | 1.17 (1.03–1.32) | 1.06 (0.90–1.25) |
| Diseased tissue: the gene's level differs in diseased tissue | 0.95 (0.87–1.03) | 0.89 (0.73–1.08) | 0.86 (0.70–1.07) |
| Curated pathway: a mutation that causes the disease in people disrupts the target's pathway | 1.10 (1.00–1.22) | 0.81 (0.59–1.10) | 1.16 (0.94–1.44) |
| **Safety risk of the target** (not specific to the disease) |  |  |  |
| People rarely carry broken copies of the gene (gnomAD LOEUF below 0.35; today's data) | 0.89 (0.81–0.99) | 1.01 (0.86–1.20) | 0.99 (0.81–1.21) |
| **The molecule** (assays of the drug itself, not evidence for the disease) |  |  |  |
| Binding to the target measured before entry | 0.83 (0.65–1.06) | 0.88 (0.67–1.17) | 1.16 (0.84–1.61) |
| Drug binds its target strongly (100 nM or better) | 1.16 (0.91–1.48) | 1.20 (0.87–1.64) | 1.13 (0.81–1.56) |
| Drug's effect measured in living cells | 0.72 (0.53–0.97) | 0.85 (0.66–1.08) | 1.04 (0.79–1.37) |
| Drug binds its target 10× more strongly than other proteins tested | 1.05 (0.87–1.26) | 1.13 (0.90–1.42) | 1.02 (0.79–1.31) |

### Does the evidence predict which programs reach approval?

| Validation | Features | AUC (95% CI) | PR-AUC (base rate) | Programs (approved) |
| :---- | :---- | :---- | :---- | :---- |
| Held-out target sets | Area, modality, novelty, year | 0.601 (0.536–0.658) | 0.126 (0.061) | 3,026 (186) |
| Temporal (later entrants held out) | Area, modality, novelty, year | 0.642 (0.561–0.709) | 0.127 (0.064) | 1,558 (99) |
| Held-out target sets | … plus all evidence lines | 0.634 (0.585–0.687) | 0.142 (0.061) | 3,026 (186) |
| Temporal (later entrants held out) | … plus all evidence lines | 0.655 (0.581–0.737) | 0.145 (0.064) | 1,558 (99) |
| Held-out target sets | Evidence lines only | 0.569 (0.506–0.641) | 0.093 (0.061) | 3,026 (186) |
| Temporal (later entrants held out) | Evidence lines only | 0.621 (0.558–0.700) | 0.112 (0.064) | 1,558 (99) |

Change in held-out AUC when each line is removed from the full model:

| Evidence removed | AUC change (95% CI) |
| :---- | :---- |
| Human genetics: inherited variants link the target to the disease | -0.025 (-0.045 to -0.002) |
| Rare inherited variants, including single-gene disease | -0.025 (-0.045 to -0.005) |
| Tumour genetics (oncology): the gene is recurrently mutated in this cancer | -0.008 (-0.026 to +0.010) |
| Mouse genetics: mice with the gene altered show the disease | +0.002 (-0.001 to +0.006) |
| Diseased tissue: the gene's level differs in diseased tissue | +0.002 (-0.006 to +0.012) |
| People rarely carry broken copies of the gene (gnomAD LOEUF below 0.35; today's data) | +0.004 (-0.000 to +0.009) |

### Confirmatory hypotheses

| Hypothesis | Measure | Estimate (95% CI) | p | Holm p | Result |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Outside oncology: genetics for the disease vs no germline genetics on the target, advancing within 4 years of Phase 2 | risk ratio | 1.71 (1.19–2.47) | 0.004 | 0.022 | supported |
| Same target in different diseases: genetics for the disease vs not (conditional logit) | odds ratio | 2.93 (1.97–4.35) | < 0.001 | < 0.001 | supported |
| Direction of genetic effect vs drug action (Open Targets direction fields): discordant < undirected < concordant | risk ratio per step | 1.04 (0.79–1.39) | 0.762 | 1.000 | not supported |
| Trials outside oncology: how the effect of genetics on missing the primary endpoint changes per step from proximal to distal endpoints (registry-posted results, FDAAA era) | ratio of risk ratios | 1.07 (0.82–1.39) | 0.633 | 1.000 | not supported |
| Genetics for the disease lowers efficacy failure more than business or operational failure (Phases 2 and 3) | ratio of risk ratios | 1.16 (0.74–1.80) | 0.525 | 1.000 | not supported |
| Outside oncology, the target's safety risk raises safety failure, and more than efficacy failure (Phases 1–3; intersection-union test) | risk ratio, safety failure | 0.94 (0.51–1.73) | 0.832 | 1.000 | not supported |
| Oncology: a gene recurrently mutated in the cancer whose mutation matches the drug, advancing within 4 years of Phase 2 | risk ratio | 1.51 (1.10–2.06) | 0.011 | 0.055 | not supported |

Added by the plan amendment, on US-developed programs:

| Hypothesis | Claim | Exposed entries | Risk ratio (95% CI) | p | Holm p | Result |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| N1 | Small molecules measured on the primary target and an off-target: at least 10-fold selective raises advancing from Phase 2 | 208 (113 targets) | 1.00 (0.66–1.50) | 0.988 | 1.000 | not supported |
| N2 | Small molecules: at most one Rule-of-5 violation raises advancing | 1,945 (802 targets) | 0.90 (0.68–1.17) | 0.425 | 1.000 | not supported |
| N2 | Neurology and psychiatry: brain-penetrant properties raise advancing | 266 (136 targets) | 1.45 (0.78–2.68) | 0.236 | 1.000 | not supported |
| N3 | Outside oncology, small molecules: potency of 100 nM or better raises advancing, human genetics and drug-likeness held fixed | 281 (149 targets) | 1.04 (0.77–1.41) | 0.796 | 1.000 | not supported |

### Which evidence translates: the registered screen

Every rule the plan registered, each against programs without it, before the rules were grouped by kind.

![Phase 2 programs, 2008–2019: each registered rule against programs without it](report/output/figures/s3_evidence_map.png)

| Evidence for the disease, known before Phase 2 | Programs (targets) | Advanced: with / without | Share of all that advanced | Risk ratio, all (95% CI) | Risk ratio, non-oncology | Risk ratio, oncology |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Inherited variants linked to the disease | 557 (247) | 29% / 15% | 21% | 1.93 (1.58–2.36) | 1.60 (1.20–2.14) | 2.18 (1.58–3.01) |
| Common variants, any strength of link to the gene | 149 (79) | 23% / 16% | 5% | 1.34 (0.94–1.91) | 1.43 (0.89–2.31) | 1.63 (0.99–2.67) |
| Common variants, strongly linked to the gene | 64 (38) | 19% / 16% | 2% | 1.00 (0.61–1.63) | 1.12 (0.59–2.10) | – |
| Common variants, moderately linked to the gene | 37 (22) | 19% / 16% | 1% | 1.07 (0.52–2.18) | – | – |
| Common variants, weakly linked to the gene | 48 (30) | 33% / 16% | 2% | 1.99 (1.13–3.49) | 2.22 (1.17–4.22) | – |
| Single-gene disease or a known disease-causing variant | 440 (192) | 30% / 15% | 17% | 1.98 (1.60–2.46) | 1.68 (1.22–2.33) | 2.06 (1.44–2.95) |
| Single-gene disease, best-established | 276 (128) | 33% / 15% | 12% | 2.26 (1.76–2.89) | 1.78 (1.24–2.56) | 2.88 (2.01–4.14) |
| Gene recurrently mutated in this cancer | 570 (135) | 23% / 15% | 17% | 1.66 (1.24–2.21) | – | 1.58 (1.15–2.18) |
| The mutation's effect matches the drug's action | 411 (91) | 23% / 16% | 12% | 1.60 (1.19–2.14) | – | 1.51 (1.10–2.06) |
| Mutant mice from published studies | 984 (435) | 23% / 15% | 29% | 1.52 (1.26–1.84) | 1.54 (1.26–1.89) | 1.38 (0.89–2.12) |
| Mutant mouse phenotype closely matches the disease | 598 (288) | 24% / 15% | 19% | 1.55 (1.29–1.86) | 1.67 (1.32–2.09) | 1.21 (0.83–1.76) |
| The gene's RNA level differs in diseased tissue | 542 (265) | 17% / 16% | 12% | 1.03 (0.73–1.45) | 0.59 (0.35–1.00) | 1.17 (0.80–1.73) |
| A curated pathway shows a disease mutation disrupting the target | 123 (44) | 22% / 16% | 4% | 1.21 (0.85–1.73) | – | – |
| **Earlier drugs on the same target** |  |  |  |  |  |  |
| A drug on the target already approved for a related disease | 1,384 (379) | 26% / 12% | 47% | 2.21 (1.81–2.69) | 2.00 (1.59–2.51) | 2.62 (1.61–4.26) |
| A drug on the target already approved, any disease | 2,680 (571) | 19% / 13% | 67% | 1.54 (1.29–1.84) | 1.50 (1.19–1.90) | 1.63 (1.20–2.22) |
| **Safety risk of the target** (not specific to the disease) |  |  |  |  |  |  |
| Most human cell types need the gene | 0 (0) | – / 16% | 0% | – | – | – |
| People rarely carry broken copies of the gene | 909 (219) | 16% / 17% | 19% | 1.01 (0.80–1.27) | 1.21 (0.92–1.59) | 0.80 (0.55–1.17) |
| Mice lacking the gene die before weaning | 2,271 (548) | 16% / 16% | 49% | 1.01 (0.84–1.23) | 0.90 (0.73–1.10) | 1.08 (0.73–1.60) |

### By endpoint

| Class of the governing primary endpoint | Trials | Missed primary endpoint | Trials with genetics for the disease | Missed: with / without genetics | Risk ratio of a miss, all readable trials (95% CI) | Risk ratio, registry-posted results (FDAAA era) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Target engagement | 64 | 28% | 22 | 32% / 26% | 1.00 (0.39–2.56) | – |
| Exploratory biomarker | 278 | 68% | 29 | 72% / 67% | 1.09 (0.83–1.43) | – |
| Regulatory surrogate (LDL-C, HbA1c, viral load…) | 1,467 | 21% | 269 | 14% / 23% | 0.96 (0.64–1.44) | 0.51 (0.26–0.99) |
| Objective physiology (6MWD, visual acuity, weight…) | 462 | 53% | 86 | 45% / 55% | 1.00 (0.70–1.41) | 1.10 (0.78–1.55) |
| Clinician-rated scale or responder index | 1,490 | 50% | 216 | 39% / 52% | 0.82 (0.60–1.12) | 0.89 (0.67–1.17) |
| Patient-reported outcome | 685 | 51% | 7 | 57% / 51% | – | – |
| Disease events (relapses, exacerbations…) | 371 | 41% | 62 | 35% / 42% | 0.83 (0.56–1.22) | 0.81 (0.47–1.38) |
| Hard outcome (death, MI, stroke…) | 174 | 50% | 15 | 40% / 51% | – | – |
| Tumour response | 180 | 63% | 35 | 60% / 63% | 0.95 (0.70–1.29) | – |
| Progression-free survival | 600 | 57% | 117 | 54% / 58% | 1.09 (0.91–1.32) | 1.06 (0.79–1.43) |
| Overall survival | 266 | 67% | 28 | 54% / 69% | 0.75 (0.53–1.07) | – |

### Which kinds of evidence predict, and whether being more specific helps

| Evidence before Phase 2 | Applies to | With it (targets) | Advanced: with / without | Adjusted risk ratio (95% CI) | Holm-corrected p |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Inherited variants linked to the disease | All | 557 (247) | 29% / 15% | 1.93 (1.58–2.36) | < 0.001 |
| Mouse genetics: knocked-out or mutant mice show the disease | All | 990 (440) | 23% / 15% | 1.52 (1.26–1.84) | < 0.001 |
| Gene recurrently mutated in this cancer | Oncology | 563 (134) | 23% / 13% | 1.58 (1.15–2.18) | 0.019 |
| Gene-knockout screens in human cells | All | 0 (0) | – / 16% | too few programs (0) to test | – |
| The gene's RNA level differs in diseased tissue | All | 542 (265) | 17% / 16% | 1.03 (0.73–1.45) | 1.000 |
| A curated pathway shows a disease mutation disrupting the target | All | 123 (44) | 22% / 16% | 1.21 (0.85–1.73) | 0.898 |
| Safety risk of the target | All | 2,424 (587) | 16% / 17% | 1.01 (0.83–1.23) | 1.000 |
| **Benchmark** (clinical precedent, not preclinical evidence) |  |  |  |  |  |
| A drug on the target already approved for a related disease | All | 1,384 (379) | 26% / 12% | 2.21 (1.81–2.69) | – |

| More specific version | Within programs with | Programs | Advanced: with / rest of the type | Adjusted risk ratio (95% CI) | Holm-corrected p |
| :---- | :---- | :---- | :---- | :---- | :---- |
| GWAS with locus-to-gene ≥ 0.8 | Inherited variants linked to the disease | 64 of 557 | 19% / 30% | 0.68 (0.39–1.19) | 1.000 |
| Mendelian evidence in a non-hereditary disease | Inherited variants linked to the disease | 132 of 220 | 30% / 23% | 1.01 (0.49–2.07) | 1.000 |
| Both common and rare variants | Inherited variants linked to the disease | 32 of 557 | 16% / 30% | 0.43 (0.21–0.88) | 0.200 |
| Drug raises function or replaces the gene, hereditary disease | Inherited variants linked to the disease | 112 of 169 | 31% / 19% | 1.85 (0.87–3.94) | 0.978 |
| Genetics agrees with the drug's direction (added after the plan) | Inherited variants linked to the disease | 281 of 557 | 30% / 28% | 1.15 (0.81–1.64) | 1.000 |
| Broken copies of the gene protect, and the drug blocks it (added after the plan) | Inherited variants linked to the disease | 37 of 557 | 30% / 29% | too few to test | – |
| Mutant mouse phenotype closely matches the disease | Mouse genetics: knocked-out or mutant mice show the disease | 599 of 990 | 24% / 20% | 1.18 (0.84–1.65) | 1.000 |
| Mouse genetics points the same way as the drug (added after the plan) | Mouse genetics: knocked-out or mutant mice show the disease | 351 of 990 | 25% / 21% | 1.17 (0.88–1.54) | 1.000 |
| Driver matches the drug (activated oncogene + inhibitor) | Gene recurrently mutated in this cancer | 399 of 563 | 23% / 21% | 0.99 (0.63–1.55) | 1.000 |
| Expression up + drug that lowers function | The gene's RNA level differs in diseased tissue | 254 of 542 | 16% / 18% | 0.97 (0.56–1.70) | 1.000 |
| Liability + drug that lowers function | Safety risk of the target | 1,756 of 2,424 | 16% / 17% | 1.04 (0.80–1.35) | 1.000 |

## Sources in detail

Each entry gives who compiles the source and from what, what this analysis takes from it, the shape of the raw response, and a real record from the cached download, trimmed to the fields used.

### ClinicalTrials.gov API v2

*Snapshot 2026-11-02, 227,130 studies · `GET https://clinicaltrials.gov/api/v2/studies?filter.advanced=AREA[StudyType]INTERVENTIONAL AND AREA[InterventionType](DRUG OR BIOLOGICAL OR GENETIC OR COMBINATION_PRODUCT)&pageSize=1000` paged by `pageToken`*

**Compiled by.** The National Library of Medicine runs the registry. Sponsors enter the protocol record and the results themselves, as FDAAA 801 requires for applicable trials. NLM reviews entries for quality but does not check them against source records.
**We use.** From the protocol section we keep status, dates, the why-stopped text, phases, sponsor and its class, design, conditions, interventions, arms, references, countries, brief summary and primary outcomes. From the results section, posted for 53,902 studies, we keep every primary outcome's values per group and every statistical analysis, plus deaths and serious adverse events per arm.
**Shape.** `{totalCount, nextPageToken, studies: [{protocolSection: {statusModule, sponsorCollaboratorsModule, designModule, armsInterventionsModule, conditionsModule, outcomesModule, referencesModule, …}, resultsSection: {participantFlowModule, baselineCharacteristicsModule, outcomeMeasuresModule, adverseEventsModule}, hasResults}]}`

```json
{"nctId": "NCT03548935", "overallStatus": "COMPLETED", "phases": ["PHASE3"],
 "leadSponsor": {"name": "Novo Nordisk A/S", "class": "INDUSTRY"},
 "startDateStruct": {"date": "2018-06-04"}, "enrollmentInfo": {"count": 1961},
 "primaryOutcomes": [{"measure": "Change in Body Weight (%)", "timeFrame": "…week 68"}],
 "outcomeMeasures[0].analyses[0]": {"pValue": "<.0001", "statisticalMethod": "ANCOVA",
   "paramType": "Treatment difference", "paramValue": "-12.44", "ciLowerLimit": "-13.37", "ciUpperLimit": "-11.51"},
 "eventGroups[0]": {"title": "Sema 2.4 mg", "deathsNumAffected": 1, "deathsNumAtRisk": 1306, "seriousNumAffected": 128}}
```

### PubMed E-utilities

*Queried at run time; each run is recorded with its date and a hash of what it returned · `esearch.fcgi?db=pubmed&term=NCT…[si]`, then `efetch.fcgi?retmode=xml`*

**Compiled by.** NCBI indexes citations from publishers and MEDLINE. A trial registration number named in an article is recorded in its data-bank list and is searchable as a secondary identifier.
**We use.** We look up only completed industry Phase 2/3 trials, started from 2008, that posted no results. A paper links to a trial when the registry lists it as a RESULT or DERIVED reference, or when PubMed lists the NCT number. This links 2,284 trials. For each paper we keep title, first author, journal, year, DOI and abstract, and the abstracts feed the outcome classifier.
**Shape.** `<PubmedArticle><MedlineCitation><PMID/><Article><Journal/><ArticleTitle/><Abstract/><DataBankList><DataBank><AccessionNumber/></DataBank></DataBankList></Article></MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="doi"/></ArticleIdList></PubmedData></PubmedArticle>`

```text
NCT03036488 (KEYNOTE-522; no posted results) -> PMID 32101663, linked by both routes
  N Engl J Med 2020, "Pembrolizumab for Early Triple-Negative Breast Cancer", Schmid P et al.
  DataBank ClinicalTrials.gov / AccessionNumber NCT03036488, doi 10.1056/NEJMoa1910549
```

### Drugs@FDA data files

*Data to 2026-10-28 · `GET https://www.fda.gov/media/89850/download`, a zip of tab-separated tables*

**Compiled by.** FDA's drug center (CDER) publishes these files from its own application records. They cover drugs and therapeutic biologics, not the vaccines, blood products and cell or gene therapies that CBER regulates.
**We use.** NDA and BLA applications: sponsor, products and active ingredients, every original and supplement submission with its class, status, date and review priority, and the links to approval letters. That is 6,394 applications.
**Shape.** `Applications.txt` (ApplNo, ApplType, SponsorName), `Products.txt`, `Submissions.txt` (ApplNo, SubmissionClassCodeID, SubmissionType, SubmissionNo, SubmissionStatus, SubmissionStatusDate, ReviewPriority), `ApplicationDocs.txt` (type 1 = letter, URL, date).

```text
Applications     125514  BLA  MERCK SHARP DOHME
Products         125514  001  SOLUTION;INTRAVENOUS  100MG/4ML  KEYTRUDA  PEMBROLIZUMAB
Submissions      125514  class 2 (EFFICACY)  SUPPL 89  AP  2021-07-26  STANDARD
ApplicationDocs  125514  SUPPL 89  letter  …/appletter/2021/125514Orig1s089s114ltr_.pdf
```

### FDA approval letters (CDER)

*Actions 2008 to 2026-10-28 · PDFs at `https://www.accessdata.fda.gov/drugsatfda_docs/appletter/<year>/<ApplNo>…ltr.pdf`, from the Drugs@FDA links*

**Compiled by.** The review division sends the letter to the sponsor when it acts, and FDA posts it. It names the approved submission and, for efficacy supplements, usually the new use it provides for.
**We use.** We fetch letters for every approved original application and every efficacy supplement. Text comes from the PDF's text layer, or from OCR when that layer is empty or garbled. An LLM records each approved use from the letter: disease, verbatim indication, qualifiers, type of change and accelerated approval.

```text
BLA 125514/S-089 + S-114 (Keytruda, 2021-07-26):
"(S-089) provides for a new indication for the treatment of patients with high-risk, early-stage
 triple negative breast cancer, in combination with chemotherapy as neoadjuvant treatment, then as
 a single agent as adjuvant treatment after surgery…"
-> use: triple-negative breast cancer · new population · not accelerated
-> use (S-114): metastatic TNBC, PD-L1 CPS ≥10 · conversion of the 2020 accelerated approval to full
```

### openFDA drug labels

*Export 2026-10-28, 262,903 labels · `GET https://api.fda.gov/download.json` lists the bulk files, e.g. `https://download.open.fda.gov/drug/label/drug-label-0001-of-0014.json.zip`*

**Compiled by.** Manufacturers submit Structured Product Labeling to FDA. openFDA republishes it in bulk with harmonised identifiers and notes that the data are not validated.
**We use.** We keep the current label of each NDA or BLA product, 5,102 in all, with its application numbers, names, UNII and the full Indications and Usage text. The approval classifier reads that text as evidence of approved uses, including uses approved before 2008.
**Shape.** `{meta, results: [{set_id, id, version, effective_time, indications_and_usage: [str], …, openfda: {application_number[], brand_name[], generic_name[], substance_name[], unii[]}}]}`

```json
{"set_id": "9333c79b-d487-4538-a9f0-71b91a02b287", "effective_time": "20260710",
 "openfda": {"application_number": ["BLA125514"], "brand_name": ["KEYTRUDA"], "unii": ["DPT0O3T46P"]},
 "indications_and_usage": ["1 INDICATIONS AND USAGE KEYTRUDA is a programmed death receptor-1 (PD-1)-blocking
   antibody indicated: Melanoma for the treatment of patients with unresectable or metastatic melanoma. …"]}
```

### CBER biologics approvals

*Actions 2015-01-09 to 2025-12-19, 324 records on 177 applications · yearly pages `https://www.fda.gov/vaccines-blood-biologics/development-approval-process-cber/<year>-biological-license-application-approvals`, live from 2023 and from the Wayback Machine before; product pages; letter PDFs at `https://www.fda.gov/media/<id>/download`*

**Compiled by.** FDA's biologics center posts a yearly table of original licence approvals and noteworthy supplements, and a page per product linking its letters. None of these products are in Drugs@FDA.
**We use.** We keep original licences and supplements that add or change an indication, population, dose or formulation, with each letter's text. 53 letters came from Wayback captures. For the 10 records without a letter, the yearly-table entry stands in.

```json
{"appl_no": "125646", "submission_type": "ORIG", "approval_date": "2017-08-30",
 "product_brand": "KYMRIAH", "proper_name": "tisagenlecleucel", "product_class": "cell_therapy",
 "url": "https://www.fda.gov/media/106989/download", "pdf_source": "fda.gov",
 "yearly_listing_text": "KYMRIAH Tisagenlecleucel | For the treatment of patients up to 25 years of age with B-cell precursor ALL …"}
```

### FDA Global Substance Registration System (UNII)

*2026-08-04, 171,912 substances and 1,047,975 names · `https://precision.fda.gov/uniisearch/archive/2026-08-04/UNII_Data_20260804.zip`, plus the matching names file*

**Compiled by.** FDA assigns each Unique Ingredient Identifier from a substance's structure or defining information. It collects the substance's names from INN, USAN, JAN, brands and sponsor codes, each tagged with its type.
**We use.** Substances, with their INN, RxNorm and PubChem cross-references, and every name in normalised form. These resolve trial intervention names to one molecular entity and merge entities that are the same substance.
**Shape.** Records: 25 tab-separated columns, including UNII, DISPLAY_NAME, RXCUI, PUBCHEM, INN_ID, INCHIKEY and SUBSTANCE_TYPE. Names: NAME, TYPE (brand, code, common, official or systematic), UNII.

```text
53AXN4NNHX  SEMAGLUTIDE  RXCUI 1991302  PUBCHEM 56843331  INN_ID 9113  SUBSTANCE_TYPE protein
  names: NN9535 (code) · NNC-0113-0217 (code) · OZEMPIC (brand) · WEGOVY (brand) · SEMAGLUTIDE [JAN] (common)
```

### MONDO disease ontology

*2026-10-06 · `https://github.com/monarch-initiative/mondo/releases/latest/download/mondo.obo`*

**Compiled by.** The Monarch Initiative merges disease terms from OMIM, Orphanet, DOID, NCIT, EFO and others into one hierarchy. Each cross-reference is tagged as an exact equivalence or a looser relation.
**We use.** We keep terms, exact synonyms, obsolete flags, the is-a hierarchy with its full ancestor closure, and the cross-references with their equivalence flag. MONDO is the target vocabulary for trial conditions and for Open Targets diseases. Its hierarchy defines disease similarity: subtypes, and Lin ≥ 0.8.

```text
id: MONDO:0005439
name: familial hypercholesterolemia
synonym: "hyperlipoproteinemia type II" EXACT []
xref: EFO:0004911 {source="MONDO:equivalentTo"}      -> equivalent
xref: ICD9:V19.8 {source="MONDO:relatedTo"}          -> not equivalent
is_a: MONDO:0001336 ! familial hyperlipidemia
```

### EFO

*Reaches the analysis only as Open Targets disease identifiers*

**Compiled by.** EMBL-EBI maintains EFO for Open Targets, the GWAS Catalog and Expression Atlas. It imports disease classes from MONDO and other ontologies and adds terms of its own.
**We use.** No EFO file. Open Targets keys 9,257 of its diseases by EFO identifiers. Each is mapped to MONDO through the disease's own MONDO cross-reference, then MONDO's declared equivalence to the EFO term. Failing both, it maps through a DOID, Orphanet, NCIT or MeSH cross-reference that points to a single MONDO term.

```text
EFO_0000768 idiopathic pulmonary fibrosis: no MONDO xref, and no MONDO term lists EFO:0000768
  -> DOID:0050156 and Orphanet:2032 are both equivalent to MONDO:0800504
```

### Mammalian Phenotype ontology

*2026-09-23 · `http://purl.obolibrary.org/obo/mp.obo`*

**Compiled by.** Mouse Genome Informatics at the Jackson Laboratory maintains it. MGI and IMPC curators use it to annotate phenotypes of mutant mice.
**We use.** The hierarchy only. A target counts as "knockout lethal before weaning" when any of its Open Targets mouse phenotypes is MP:0010770 *preweaning lethality* or a descendant. That flags 688 genes.

```text
id: MP:0011100
name: preweaning lethality, complete penetrance
is_a: MP:0010770 ! preweaning lethality
```

### Gene symbols and identifiers

*Project catalogue, resolved through HGNC 2026-10-16 · `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt`*

**Compiled by.** HGNC approves one symbol per human gene and records each gene's previous symbols and aliases. The project's own catalogue of 26,957 human proteins adds Ensembl identifiers, Pharos development level and family, and RefSeq summaries; some of its symbols predate HGNC renames.
**We use.** A target the LLM names is accepted when the symbol is a catalogue protein, or an HGNC approved, previous or alias symbol of one (an alias two genes share is not used). Ensembl identifiers join targets to Open Targets, gnomAD and DepMap.
**Shape.** Tab-separated, one approved gene per row: `hgnc_id, symbol, name, locus_group, alias_symbol, prev_symbol, entrez_id, ensembl_gene_id, uniprot_ids, …`, with lists separated by `|`.

```text
HGNC:11701  CRIPTO  cripto, EGF-CFC family member  protein-coding gene  prev_symbol TDGF1  ensembl ENSG00000241186
TDGF1 (previous) -> CRIPTO · CTGF (previous) -> CCN2 · CD20 (alias) -> MS4A1 · TIM3 (alias) -> HAVCR2
```

### ChEMBL mechanisms of action

*ChEMBL 37 (2026-05-01), 7,561 mechanisms · `GET https://www.ebi.ac.uk/chembl/api/data/mechanism.json?limit=1000&offset=…`, then `target.json` and `molecule.json` for the ids they name*

**Compiled by.** EMBL-EBI curators assign each approved or clinical-stage drug its molecular targets and action type, with references from labels and the literature.
**We use.** Only as hints. When the LLM assigns an entity's targets, it sees every mechanism of the parent molecule of each of its ChEMBL ids, as "SYMBOL: action" for each human gene of the target; its own answer is what we store. A target's genes are its UniProt components mapped to HGNC, so a complex or receptor family keeps all of them (1,257 mechanisms name more than one gene); mechanisms with no human gene, such as antibacterials, are shown as text.
**Shape.** `{mechanisms: [{mec_id, molecule_chembl_id, parent_molecule_chembl_id, target_chembl_id, action_type, mechanism_of_action, …}], page_meta: {next, …}}`; a target's `target_components[{accession}]` give its genes.

```json
{"mec_id": 8862, "molecule_chembl_id": "CHEMBL4297839", "target_chembl_id": "CHEMBL4383", "action_type": "AGONIST",
 "mechanism_of_action": "Gastric inhibitory polypeptide receptor agonist"}
{"mec_id": 8994, "molecule_chembl_id": "CHEMBL4297839", "target_chembl_id": "CHEMBL1784", "action_type": "AGONIST",
 "mechanism_of_action": "Glucagon-like peptide 1 receptor agonist"}
```

Tirzepatide's hints: GIPR: agonist, GLP1R: agonist.

### ChEMBL bioactivities

*ChEMBL 37 (2026-05-01), 137,580 measurements of 3,460 of 7,459 parent molecules · the release's MySQL dump, `https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_mysql.tar.gz`, tables `activities`, `assays`, `docs`, `target_dictionary`, `target_components`, `component_sequences`, `molecule_dictionary` and `molecule_hierarchy`*

**Compiled by.** EMBL-EBI curators extract bioactivity measurements from medicinal chemistry journals and patents, and research groups and companies deposit screening datasets directly. Each measurement is tied to an assay (its type, binding or functional, and its format, such as cell-based or purified protein), a target and the document that reported it. ChEMBL converts half-maximal concentrations and affinity constants to pChEMBL, the negative log of the molar value, flags values it judges doubtful and marks values that repeat an earlier paper's.
**We use.** Every measurement with a pChEMBL value against a human target, for every form of each ChEMBL parent molecule matched to an entity with a development program (the routes are in the evidence methods): 137,580 after dropping 23,613 repeat citations and 0 flagged as doubtful (ChEMBL gives a pChEMBL value only to measurements it has not flagged), on 3,646 targets from 16,138 documents. Each document's year (a paper's publication year, a patent's year, a dataset's deposition year) dates its measurements. A target's genes are its UniProt components mapped to HGNC, as for mechanisms.
**Shape.** A MySQL dump with many rows per `INSERT`: `activities(activity_id, assay_id, doc_id, molregno, standard_type, pchembl_value, data_validity_comment, potential_duplicate, …)`, `assays(assay_id, chembl_id, assay_type, bao_format, tid, …)`, `docs(doc_id, chembl_id, year, journal, src_id, …)`.

```
INSERT INTO `activities` VALUES (…,'IC50',…,NULL,0,7.40,…)   imatinib, Abl kinase, binding assay, protein format
docs: CHEMBL1144977  Bioorg Med Chem Lett  2003
```

### gnomAD constraint

*v4.1 · loaded by earlier project code*

**Compiled by.** The Broad Institute's gnomAD compares each gene's observed loss-of-function variants, in exomes and genomes from about 800,000 people, with the number a mutation model expects. LOEUF is the upper bound of the 90% interval of observed over expected, and a low value means the gene does not tolerate loss of function.
**We use.** A target is LoF-intolerant when its LOEUF is below 0.35. That flags 1,385 of 18,164 genes. The value is today's, not the value at phase entry.

```text
PCSK9   pLI 1.1e-20  LOEUF 1.25    missense z 0.59
POLR2A  pLI 1.0      LOEUF 0.161   missense z 9.21
```

### DepMap gene essentiality

*DepMap Public 19Q4, 20Q4, 21Q4, 22Q4, 23Q4 and 24Q4 · the common-essential file of each release's figshare record (`Achilles_common_essentials.csv` through 20Q4, `CRISPR_common_essentials.csv` in 21Q4, `CRISPRInferredCommonEssentials.csv` from 22Q4), e.g. `https://api.figshare.com/v2/articles/27993248/files`*

**Compiled by.** The Broad Institute's Cancer Dependency Map knocks out every gene by CRISPR in about a thousand cancer cell lines, and Chronos estimates each gene's effect on growth. DepMap's inferred common-essential list holds the genes whose knockout ranks among the most depleting in most lines.
**We use.** The list from the last release of each year, 2019 to 2024 (2,149 genes in 19Q4, 1,523 in 24Q4), keyed by Entrez id and mapped to Ensembl through HGNC. A target is flagged essential in most cell lines when it is on the latest list from before the program entered the phase. DepMap first published the list in 19Q2, so no list covers an earlier year. Through 20Q4 the list comes from the Broad's Achilles screens alone; from 21Q4 it combines them with the Sanger Project Score screens.
**Shape.** One column, `Essentials`, each row `SYMBOL (Entrez id)`.

```text
Essentials
AAMP (14)
AARS1 (16)
POLR2B (5431)
```

### Open Targets Platform: associations

*26.09 · `https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/output/association_by_datasource_direct/*.parquet` and `…/disease/`*

**Compiled by.** EMBL-EBI, the Wellcome Sanger Institute and partners run Open Targets. It maps evidence from about 20 resources to Ensembl genes and to disease terms (MONDO, EFO, HP, Orphanet) and scores each item from 0 to 1. Per target, disease and datasource, it combines the items into one association score with a weighted harmonic sum. A "direct" association counts only evidence annotated to that exact disease, not to its subtypes. Each association carries a yearly series of its cumulative score.
**We use.** Direct associations from the 17 datasources below, for targets of drugs in industry programs. We keep each evidence item with the year it became known, so evidence is taken as of the year before phase entry; undated items count only on today's data.
**Shape.** `targetId, diseaseId, aggregationValue (datasource), associationScore, evidenceCount, timeseries[{year, associationScore, yearlyEvidenceCount}]`; diseases: `id, name, dbXRefs[], therapeuticAreas[]`.

```json
{"targetId": "ENSG00000169174", "diseaseId": "MONDO_0005439", "aggregationValue": "eva",
 "associationScore": 0.875, "evidenceCount": 829,
 "timeseries": [{"year": 2018, "associationScore": 0.0}, {"year": 2019, "associationScore": 0.704},
                {"year": 2021, "associationScore": 0.800}, {"year": 2026, "associationScore": 0.875},
                {"year": null, "associationScore": 0.875}]}
```

PCSK9 · familial hypercholesterolemia, ClinVar evidence.

### Open Targets Platform: evidence

*26.09 · `…/output/evidence_<datasource>/*.parquet` and `…/mouse_phenotype/`*

**Compiled by.** One row per supporting item: a variant, study, curated assertion, mouse model, expression contrast or reaction. Each row has a 0–1 score and the upstream statistic. Where the source allows, it also has a date, a confidence grade, and the direction of effect on the target (loss or gain of function) and on the trait (risk or protection).
**We use.** Every row for program targets. The Phase 2 analysis groups them into families and strength tiers, such as locus-to-gene ≥ 0.8, burden p < 2.5e-6, ClinGen definitive or strong, and PanelApp green. Mouse phenotypes give the knockout-lethality flag.
**Shape.** `id, targetId, diseaseId, datasourceId, score, resourceScore, confidence, publicationDate, directionOnTarget, directionOnTrait, variantFunctionalConsequenceId, literature[]`, plus source-specific fields such as `studyLocusId`, `beta`, `pValueMantissa`/`pValueExponent`, `clinicalSignificances`, `biologicalModelAllelicComposition`, `log2FoldChangeValue`.

```json
{"datasourceId": "gene_burden", "targetId": "ENSG00000169174", "diseaseId": "EFO_0022275",
 "projectId": "AstraZeneca PheWAS Portal", "cohortId": "UK Biobank 470k", "statisticalMethod": "flexdmg",
 "studyCasesWithQualifyingVariants": 584, "beta": -0.527, "pValueMantissa": 2.107, "pValueExponent": -40,
 "score": 1.0, "directionOnTarget": "LoF", "directionOnTrait": "protect", "publicationDate": "2021-08-10"}
```

PCSK9 loss of function lowers free cholesterol in very small VLDL.

| Datasource | Upstream and how Open Targets builds it | A row asserts | Example (target · disease · value) |
| :---- | :---- | :---- | :---- |
| GWAS credible sets | GWAS Catalog and summary statistics, fine-mapped; genes assigned by the locus-to-gene model | A fine-mapped locus implicates the gene; score = locus-to-gene | PCSK9 · LDL cholesterol · 0.987 |
| Gene burden | Rare-variant burden tests in exome cohorts (AstraZeneca PheWAS, Genebass, Regeneron, FinnGen and others) | Qualifying variants associate with the trait; effect, p, direction | PCSK9 · VLDL free cholesterol · β −0.53, p 2e-40, LoF protective |
| ClinVar (EVA) | ClinVar germline submissions via EMBL-EBI | A variant is classified for the disease; review status as confidence | PCSK9 · hypercholesterolemia AD3 · pathogenic, multiple submitters |
| Genomics England PanelApp | Diagnostic gene panels | Gene is on the disease's panel; green (diagnostic grade) or amber | PCSK9 · familial hypercholesterolaemia panel · green |
| Orphanet | Expert-curated gene–rare disease links | Gene causes or is associated with the disease | PCSK9 · homozygous FH · assessed |
| Gene2Phenotype | EMBL-EBI curated panels | Gene–disease link with allelic requirement; definitive to limited | LDLR · hypercholesterolemia · definitive, monoallelic |
| ClinGen | Gene–disease validity expert panels | Validity classification, definitive to refuted | PCSK9 · hypercholesterolemia AD3 · definitive (2018) |
| UniProt literature | UniProtKB disease annotations, from OMIM and the literature | Gene is involved in the disease | PCSK9 · hypercholesterolemia AD3 · high, 5 papers |
| UniProt variants | UniProtKB curated disease variants | A specific variant causes the disease | LDLR · FH type 1 · rs879254753 |
| Cancer Gene Census | COSMIC census drivers with per-tumour mutation counts | Gene drives the tumour type; oncogene (GoF) or suppressor (LoF) | EGFR · ovarian adenocarcinoma · GoF, 24/54 samples |
| IntOGen | Driver discovery over tumour cohorts (TCGA, PCAWG) | Gene is a significant driver in the cohort | EGFR · lung adenocarcinoma · p 2e-48, 7 methods |
| ClinVar somatic | ClinVar somatic submissions | A somatic variant is classified for the disease | LDLR · FH type 1 · pathogenic, expert panel |
| IMPC | IMPC and MGI mouse models, matched to diseases by PhenoDigm phenotype similarity | The mutant's phenotypes resemble the disease's | PCSK9 · hyperlipoproteinemia V · knockout, PhenoDigm 95 |
| Expression Atlas | Disease-versus-normal differential expression experiments | Gene is differentially expressed in the disease | PCSK9 · psoriasis · log2FC +2.5 |
| Reactome | Curated disease reactions | A variant perturbs a reaction in a disease pathway | CFTR · cystic fibrosis · F508del binds ERAD machinery |
| CRISPR | Project Score knockout fitness screens in cancer lines (Behan et al. 2019; re-analysed by Pacini et al. 2024, which Open Targets now dates every row by) | Gene is a fitness dependency in that cancer type | KRAS · plasma cell myeloma · priority 78 |
| CRISPR screens | CRISPRbrain screens in iPSC-derived neurons | Perturbing the gene shifts a screen phenotype | LDLR · neurodegeneration · log2FC −5.8 |
| Mouse phenotypes | IMPC and MGI phenotype annotations (MP terms), not linked to a disease | A mutant allele shows the phenotype | PCSK9 · decreased circulating LDL cholesterol |

We leave out three datasources. Clinical precedence and cancer biomarkers come from drugs' clinical records, so they would leak the outcome. Europe PMC counts literature co-mentions of gene and disease, which is attention, not evidence. For PCSK9 and familial hypercholesterolemia, clinical precedence alone scores 0.97.

