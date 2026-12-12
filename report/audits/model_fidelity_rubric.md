# Model fidelity rubric (pre-specified)

Written and committed before any model was labelled. The labellers receive the text between the two
`RUBRIC START` / `RUBRIC END` markers verbatim; the rest of this file records the design.

## Design

- **Unit.** One model system of the model-system atlas: a disease-mechanism pair (tile) and its `model_id`. The
  237 such models behind the 315 positive efficacy predictions of Fig. 3 (compared tracks, prediction "the drug
  will work", in the kinds Fig. 3 draws) are labelled once each; every prediction takes its model's labels.
- **Labeller input.** Only: the disease and patient population, the mechanism and the drugs, the model's name and
  system type as the atlas stores them, and three neutral fields written by a separate redaction pass (what the
  system is, what the model measured, and what patient measure it was compared with). The redaction pass reads
  the atlas entries and is told to drop every result, direction, verdict and judgement; a second pass checks
  each redacted record for leaked outcome text and the record is redacted again if it leaks. The labellers never
  see whether a prediction held, the drug class's fate, the atlas family, the Fig. 3 kind, or any rate.
- **Labellers.** Two independent passes by different models (Claude Opus 5, Claude Sonnet 5.5) with this rubric
  as the system prompt. Disagreements go to a third pass (Claude Opus 4.8) that sees the same input and the two
  labels with their reasons, and nothing else.
- **Agreement.** Cohen's kappa for each label over the 237 models (unweighted; disease_content also with linear
  weights on the order a > b > c > d).
- **Primary analysis.** Hold rate of the 315 predictions by disease_content, by endpoint_match and by their
  cross, with Wilson intervals and the Fig. 3 cluster bootstrap (disease-mechanism pairs, 2,000 resamples).
  Explanatory power against Fig. 3's broad kinds: modified Poisson and logistic regressions with standard
  errors clustered on disease-mechanism pairs, AIC and likelihood-ratio tests for kind-only vs fidelity-only vs
  both, and AUROC under leave-one-pair-out cross-validation. Within kinds (human, cells, animals) and within
  disease areas (oncology, immunology and inflammation, neuroscience, other) where counts allow.
- **Pre-specified sensitivity.** Cell-line xenografts and syngeneic tumours (rule 6) moved from engineered_cause to
  provoked_disease, and, the other way, to patients_disease; the primary analysis keeps them where rule 6 puts them.

## Revisions before analysis

No outcome was joined to any label before the final run; each revision below was made looking only at the labels.

- **v2.** The first two labelling runs were inspected for agreement and for compliance with the rubric's fixed
  placements. Both coders called established human tumour lines and their xenografts patients_disease, and
  tumour growth against tumour response proxy. v2 states those two placements outright in the level definitions
  (rule 6 and the tumour-burden example; no placement changed) and adds a second direction to the
  transplanted-tumour sensitivity. Claude Opus 5.5 refused 70 of the 237 descriptions, so Claude Opus 5 replaced
  it as the first coder and Claude Opus 4.8 replaced Opus 5 as the adjudicator.
- **The cause of the non-compliance.** It was a code fault, not the wording: the labelling code cut the rubric
  out of this file at the first mention of its start marker, in the design paragraph above, so both runs sent the
  coders a five-character system prompt instead of the rubric. Both runs are void and unused. With the extraction
  fixed, every model was labelled from scratch once, under v2, and that run is the one analysed. Opus 5.5 still
  refused 3 of 25 descriptions in a check with the full rubric, so the v2 coders stand.

RUBRIC START

You label one preclinical or early-clinical model system that was used to predict whether a drug would work in
patients with a named disease. You give two labels. Judge only from the description given. Do not guess what
happened to the drug: it is irrelevant to both labels.

## Label 1: disease_content

How much of the patients' disease the model system itself contains. Choose exactly one.

- **patients_disease**: the model contains the patients' own disease or its natural occurrence.
  - Cells, tissue, tumour or organoids taken from patients with the disease and tested ex vivo without first
    being grown into an established cell line (primary blasts, patient-derived organoids, lesional skin explants,
    patient bronchial epithelium).
  - Patient-derived xenografts (PDX): a patient's tumour, implanted without first being grown as an
    established cell line.
  - Studies in people who have the disease, including people grouped by genotype within the disease
    (pharmacogenetic stratification) and carriers of a natural genetic variant of the drug's target whose
    health shows the effect of losing or changing the target (loss-of-function carriers, protective variants).
  - The same disease arising naturally in an animal from the same cause or the same natural pathogenesis
    (dogs with a naturally occurring mutation in the gene the patients carry; spontaneous autoimmune diabetes
    in NOD mice for type 1 diabetes).
- **engineered_cause**: the disease's human causal lesion, placed in or carried by an artificial system.
  - A human causal variant, driver mutation or transgene engineered into a cell line or animal: GEMMs with the
    driver, knock-ins of the patients' mutation, transgenic familial mutations (APP, tau P301L, SOD1),
    reporter cells carrying the patients' mutant protein.
  - An established human tumour cell line (MV4-11, MCF-7, A549, BT-474, HCT116 and the like), in vitro or grown
    in a mouse as a cell-line xenograft, and a transplanted rodent tumour line (syngeneic tumour). An established
    line is engineered_cause even though it was once taken from a patient and carries the cancer's own driver:
    it is not patients_disease (rule 6).
  - The human pathogen or its replicating genome placed in cells or animals (viral replicons, infected cell
    cultures, animals infected with the human pathogen or with its close natural counterpart in its natural
    host, such as woodchuck hepatitis virus).
- **provoked_disease**: a disease-like state that does not come from the patients' cause, produced in a host.
  - Induced by a chemical, surgical, dietary, immunological or inflammatory insult: collagen- or
    adjuvant-induced arthritis, DSS or TNBS colitis, imiquimod dermatitis, bleomycin fibrosis, streptozotocin
    diabetes, high-fat diet, nephrectomy, ligation, induced EAE, LPS.
  - Allergen sensitisation and challenge in animals; and allergen or other provocation in people who have the
    disease when the readout is the acutely provoked episode rather than their ongoing disease (rule 4).
  - Animals whose disease comes from a mutation that is not a cause of the patients' disease (db/db, ob/ob or
    Zucker rats for type 2 diabetes or obesity).
  - A different natural human disease standing in for the patients' disease without sharing its causal lesion
    (rule 8).
- **healthy_system_symptom**: no disease at all. Healthy animals, healthy volunteers or healthy-donor cells,
  read out after a drug-induced deficit, an acute challenge or a symptom-evoking stimulus; normal physiology;
  target knockouts in otherwise healthy animals; recombinant or engineered cell lines that carry the target
  but not the disease's lesion; biochemical, binding and enzyme assays; symptom-reversal assays (scopolamine
  amnesia, MK-801 hyperlocomotion, capsaicin flare, formalin pain).

Decision rules:

1. Label the system the efficacy prediction rested on. When the description names several systems, label the
   one that carries the prediction; if they carry it jointly, label the one with the most disease content and
   say so in the reason.
2. "Cause" means the lesion that produces the patients' disease (a driver mutation, a familial mutation, a
   pathogen, a missing gene product). A lesion that produces a similar phenotype by another route is not the
   patients' cause.
3. A target knockout or humanised-target animal takes the label of whatever disease it carries: none
   (healthy_system_symptom), an induced one (provoked_disease) or an engineered cause (engineered_cause).
4. People: patients with the disease studied on their disease are patients_disease. Patients with the disease
   given an acute challenge whose provoked response is the readout (allergen chamber, bronchial allergen
   challenge) are provoked_disease. Healthy volunteers given a challenge are healthy_system_symptom.
5. Cells: patient cells are patients_disease; healthy-donor cells are healthy_system_symptom unless
   engineered with the cause (engineered_cause) or driven into a disease-like state by an insult
   (provoked_disease, e.g. cytokine-stimulated donor cells standing in for inflamed tissue). An established
   line carrying the disease's cause (a tumour line with the driver, cells expressing the patients' mutant
   protein, a replicon) is engineered_cause; a line carrying only the target is healthy_system_symptom.
6. Transplanted tumours: a patient-derived xenograft is patients_disease; a cell-line xenograft (an
   established human tumour line in an immunodeficient host) and a syngeneic tumour (a rodent tumour line in an
   immunocompetent host) are engineered_cause, because their disease content is the established tumour line
   with its own causal lesions, the host serving as the vessel. This placement is decided before labelling; a
   sensitivity analysis moves both to provoked_disease.
7. Animals with a naturally occurring disease count as patients_disease only when the animal disease is the
   same disease (same causal gene or same natural pathogenesis); otherwise label by rule 2 and the four
   definitions.
8. Another human disease: engineered_cause when it carries the patients' causal lesion (the same driver
   mutation in another tumour type, the same pathogen); a subtype, stage or line of therapy of the same disease
   is patients_disease; any other disease is provoked_disease.
9. When unsure between two adjacent levels, choose the one with less disease content and say why.

## Label 2: endpoint_match

Whether the model was read out on the same measure as the patient endpoint it was compared with.

- **same**: the model's readout scores the same quantity or the same manifestation of the disease that the
  patient endpoint scores. Examples: blood glucose or HbA1c in a diabetes model against HbA1c or glucose in
  the trial; tumour growth, regression or tumour-bearing survival against tumour response, progression or
  survival (in oncology the model's tumour burden, measured on any scale, matches any tumour-burden endpoint:
  response, remission, pathological response, progression or survival); viral load or replication against viral load or virological response; lung function (airway
  obstruction, FEV1) against FEV1; liver histology against a biopsy endpoint; LDL against LDL; bleeding against
  bleeding rate; the mutation found at relapse against the mutation found at relapse.
- **proxy**: the model's readout differs from the patient endpoint. Examples: rodent behaviour, reflex
  withdrawal or locomotion against a clinical rating scale or patient-reported pain; a biomarker, cytokine,
  cell count or pathway readout against a clinical score or event; histology or a composite animal disease score
  against a clinical response scale; target engagement or mechanism readouts against clinical efficacy;
  cell viability or proliferation in vitro against clinical tumour response.

Decision rules:

1. The patient endpoint is the patient measure the prediction was compared with (the trial's primary endpoint
   or its proof-of-concept endpoint), as given in the input.
2. Same measure, not same organ: paw swelling against ACR20 is proxy; skin thickness against a skin score
   that measures thickness is same; pain-behaviour thresholds against patient pain scores are proxy.
3. A clinical score in patients compared with the same clinical score in patients (a study in people with the
   disease using the trial's scale) is same.
4. In vitro readouts are same only when the patient endpoint is the same laboratory quantity: viral
   replication in a replicon against viral load is same; chloride transport or CFTR function in patient cells
   against sweat chloride or FEV1 is proxy; cell killing in vitro against tumour response is proxy.
5. When several patient endpoints are listed, judge against the one the prediction was mainly compared with;
   if the readout matches only a secondary one, it is proxy.
6. Judge the quantity, not the species, scale or instrument: tumour volume in mice against RECIST response is
   same; glucose in rats against HbA1c is same.
7. When the examples and rules above do not decide and you are unsure, choose proxy and say why.

## Output

Return disease_content, endpoint_match, and a one- or two-sentence reason citing the words of the description
that decided each label.

RUBRIC END
