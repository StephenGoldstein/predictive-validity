# Markers of a predictive model: hypotheses and rubric (pre-specified)

Written and committed before any new label was made and before any marker below was joined to an outcome. The
labellers receive the text between the `RUBRIC START` and `RUBRIC END` marker lines verbatim.

## Question

Among the 315 positive efficacy predictions behind Fig. 3 (237 models, 117 disease-mechanism pairs), which features
of the model, of how it was used, and of the setting it was used in mark the predictions that held in patients,
beyond the one marker already established (report/audits/model_fidelity_rubric.md: whether the model carries the
disease or its cause, 45% against 20%)?

## What was already known when this was written

- The hold rates by disease_content, endpoint_match, kind, model family and disease area (PR #269).
- A rough tally by species from keywords in model names (mouse 37/124, rat 9/31, monkey 3/10, dog 4/6, pig 0/3).
- The handful of patient-derived systems and which of them held.

So H1 (species) and the family-level patterns are not blind hypotheses. Everything else below was written without
seeing its split.

## Hypotheses

Each is stated with the direction expected. "Held more often" means a higher share of positive predictions
confirmed in patients.

Blind-coded from the model description (labels below):

- **H1 species.** Within animal models, a species closer to people (non-human primate, other non-rodent) does not
  hold more often than a rodent. Pharmacological closeness is expected to matter for dose, not efficacy.
- **H2 target relation.** A model holds more often when the drug's target is itself the cause the model carries
  (the_cause) than when the target is a mediator of the disease process or acts on a symptom.
- **H3 population match.** A model holds more often when the trial's patients share its driver (same_driver) than
  when the driver is present in only some of them or in a rare form (subset_driver) or is not theirs
  (different_or_unknown).
- **H4 mechanism contained.** A model holds more often when it contains every cell type and tissue the drug's
  mechanism needs (complete) than when one is missing (missing_component).
- **H5 readout level.** A model read on organ function or a whole-organism outcome holds more often than one read
  on a molecular or cellular marker.
- **H6 patient endpoint type.** A prediction holds more often when the patient endpoint is measured by an
  instrument or is an event (measured) than when a clinician or patient rates it (rated).
- **H7 conserved physiology.** A model holds more often when it and the trial read the same quantitative
  physiological variable that exists alike in the model species and in people.

Blind-coded from a second redacted field describing the experiment's design (not stated is a level):

- **H8 timing.** In induced, implanted or progressive models, treating established disease holds more often than
  dosing before or at induction.
- **H9 background therapy.** A model tested on top of the standard treatment patients receive holds more often
  than one tested alone.
- **H10 duration.** A model dosed for weeks or longer holds more often than one read within days.

Stored in the atlas (no labelling):

- **H11 clinical product.** Testing the clinical molecule itself (product_in_model) holds no more often for
  efficacy than testing a surrogate; it is expected to matter for dose predictions.
- **H12 agreement between models.** A prediction holds more often when more independent model families gave a
  positive efficacy prediction for the same disease-mechanism pair.
- **H13 a carrying model among them.** A provoked or healthy model's prediction holds more often when a model that
  carries the disease or its cause also predicted efficacy for the same pair.
- **H14 prediction level.** A patient-level prediction (which patients respond) holds more often than a
  class-level one.
- **H15 source.** A model reported in a regulatory filing or by the sponsor holds as often as one reported only
  in the academic literature (model_filed, model_src_tier).
- **H16 trial population.** A prediction holds more often when the compared patients were selected by a biomarker
  or genotype (population_group).
- **H17 era.** No trend with the year the model was first used.
- **H18 modality and route.** Reported descriptively.

From the evidence stored for the pair's member drugs at Phase 2 entry (any member):

- **H19 precedent.** A prediction holds more often when a drug on the same target was already approved for the
  same or a close disease before entry (best_approval).
- **H20 human genetics.** A prediction holds more often when inherited variants link the target to the disease
  (genetic_strength strong or supported), and in cancer when the gene is recurrently mutated (mutation).
- **H21 engagement in people.** A published study showing the drug acting on its target in people before entry
  (in_people) does not raise the hold rate.
- **H22 potency.** A potent drug (best potency 100 nM or better) holds more often than a weaker one.
- **H23 disease class.** Reported as a stratum: whether the carrying-model gap survives within each class of
  disease (preclin.disease_class) as it does within disease area.

## Analysis

- **Unit and outcome.** One positive efficacy prediction; held or contradicted, as the atlas adjudicated it.
- **Per marker.** Share held at each level, with the Fig. 3 cluster bootstrap (disease-mechanism pairs, 2,000
  resamples) and Wilson intervals.
- **Tests.** Logistic regression with standard errors clustered on pairs, a joint Wald test of the marker's
  levels: (i) alone; (ii) adjusted for carrying the disease or its cause (the two-level split of
  disease_content); (iii) adjusted for disease area. Test (ii) is primary: a marker counts only if it adds to the
  established one. "Not stated" and "not applicable" levels are left out of a marker's test and their counts
  reported.
- **Multiplicity.** Benjamini-Hochberg across all markers' primary tests; a marker is reported as supported at a
  false-discovery rate of 10% and as suggestive at an unadjusted P below 0.05. All of it is exploratory: there
  is no held-out cohort.
- **Within the two groups.** Each marker's hold rates separately among carrying models and among provoked or
  healthy models, since several markers are only defined, or only vary, in one group.
- **Together.** A logistic model of carrying plus the supported and suggestive markers against carrying alone:
  likelihood-ratio test, and AUROC under grouped 10-fold cross-validation over pairs, repeated 20 times.
- **Control.** The stored markers against the atlas's positive dose predictions, where H11 expects an effect
  and the efficacy markers expect none.

## Labelling

As in model_fidelity_rubric.md: two independent passes (Claude Opus 5, Claude Sonnet 5.5) with the rubric as the
system prompt, disagreements to a third pass (Claude Opus 4.8) that sees the description and both labels.
The labellers see the blinded description of PR #269 (disease, population, mechanism, drugs, model name, system
type, system, model readout, patient endpoint) and one further redacted field, design, written by a redaction
pass under the same no-results rule and checked for leaks in the same way. They never see whether a prediction
held. Cohen's kappa is reported per label.

## Amendment after the first analysis (made having seen the first results)

- **Design read from the source.** The atlas entries state when dosing began for 88 of the 237 models, the
  background therapy for 111 and the duration for 28, too few to test H8 to H10. For every animal or ex vivo
  model with any of the three not stated, a pass with web search reads the model's own publication (the sources
  the atlas cites for it) and writes the same four design items under the same no-results rule; the text is
  checked for leaks as before. The two coders then label timing, background_therapy and duration again from
  that text under the unchanged rubric, and a label from this second pass replaces the first only where the
  first was not_stated. The other seven labels are not relabelled. The pass that reads the publication sees its
  results; the coders do not.
- **model_filed is not a marker.** A model is reported in a regulatory filing only when a member drug was
  filed, which follows from the outcome (59 of the 73 predictions with a filed model are in pairs with an
  approved drug). H15 is reported and left out of every joint model and of the multiplicity family.
- **Exploratory, not pre-specified:** the tally of markers a prediction has, and the cross of target_relation
  with population_match among carrying models.

RUBRIC START

You label one preclinical or early-clinical model system that was used to predict whether a drug would work in
patients with a named disease. You give ten labels. Judge only from the description given. Do not guess what
happened to the drug: it is irrelevant to every label. Where the description does not let you decide a label that
offers not_stated, choose not_stated; never fill a gap from what you know about how such models are usually run.

## 1. species

The species of the living system or the cells in which the drug's effect was read.

- **human**: people, or cells, tissue or tumours taken from people, including human cell lines in culture.
- **nonhuman_primate**
- **other_nonrodent**: dog, pig, rabbit, sheep, cat, ferret, woodchuck, bird, fish or any other non-rodent animal.
- **rodent**: mouse, rat, hamster, guinea pig, gerbil. A human tumour or human cells grown inside a mouse is
  rodent: the host is the living system.
- **none**: a computational, biochemical or cell-free system.

If several species were used as one model, label the one the efficacy readout came from; if the readout came from
more than one, label the one closest to people.

## 2. target_relation

How the drug's target relates to what drives the disease in the model.

- **the_cause**: the target is itself the lesion that drives the model's disease, or the drug replaces or repairs
  it: the mutated, missing, amplified or fused gene product the model carries; the pathogen's own protein; the
  deficient protein being replaced; the antigen that defines the tumour cell for a drug that kills cells carrying
  it.
- **mediator**: the target is a step in the disease process that the model's driver or trigger sets off (a
  cytokine, receptor, enzyme or cell type downstream of the cause), not the cause itself.
- **symptom**: the drug acts on the physiology that produces a symptom or a measured variable, independent of
  what caused the disease (a bronchodilator, an analgesic, a glucose-lowering or pressure-lowering mechanism, a
  neurotransmitter receptor targeted to improve cognition or mood).

If between two levels, choose the later one in this list.

## 3. population_match

Whether the patients in whom the prediction was tested share the driver of disease the model has.

- **same_driver**: the patients tested are defined by the same driver as the model: selected for the same
  mutation, fusion, amplification or antigen; infected with the same pathogen; lacking the same protein; or the
  model is those patients themselves or their own cells or tissue.
- **subset_driver**: the model's driver is found in only some of the patients tested, or is a rare or familial
  form while the patients tested were not selected for it (a familial mutation model for sporadic disease; one
  tumour line or one genotype for an unselected tumour population).
- **different_or_unknown**: the model's disease or symptom was produced by a trigger that is not what causes the
  patients' disease (a chemical, surgical, dietary, immune or allergen insult; an acute pharmacological
  challenge), or the model is a healthy system.

## 4. mechanism_contained

Whether the model system contains the cells and tissues through which the drug must act to produce its effect in
patients.

- **complete**: everything the mechanism needs is in the model (a kinase inhibitor acting inside the tumour cells
  the model contains; a drug acting on the liver in an intact animal).
- **missing_component**: something the mechanism needs is absent or not the patients' (an antibody that works
  through immune effector cells tested in an immunodeficient host or in isolated target cells; an immune-mediated
  or systemic mechanism tested in a culture of one cell type; a drug specific to the human target tested where
  only the animal's target is present).
- **not_stated**: the description does not let you tell.

## 5. readout_level

What level the model's efficacy readout sits at.

- **molecular_cellular**: a molecule, marker, signalling event, cell count, cell death, proliferation or
  viability, in culture or sampled from an animal or person.
- **tissue_organ**: the size, structure or function of a tissue or organ, or a physiological quantity of the
  whole body (tumour volume, histology score, lung function, joint swelling, blood glucose, blood pressure,
  viral load in blood, bone density).
- **organism**: behaviour, a symptom score, a clinical score of the whole animal or person, survival, or a
  clinical event.

If several readouts made the prediction, label the highest level among them (organism above tissue_organ above
molecular_cellular).

## 6. patient_endpoint_type

How the patient endpoint the prediction was compared with is obtained.

- **measured**: an instrument, a laboratory test, imaging read by fixed criteria, a count or an event (HbA1c,
  viral load, LDL cholesterol, FEV1, tumour response by RECIST, survival, fracture, bone density, factor
  activity, relapse confirmed by test).
- **rated**: a clinician or the patient scores it (a symptom scale, a pain score, a cognitive or psychiatric
  rating scale, a disease activity index with rated components such as ACR20, PASI or EASI, a global impression,
  a quality-of-life or function questionnaire).
- **not_stated**

If the endpoint is a composite, label rated when any rated component can decide it.

## 7. conserved_physiology

- **yes**: the model readout and the patient endpoint are the same quantitative physiological variable, one that
  exists alike in the model species and in people and is measured in the same units or on the same assay in both
  (blood glucose or HbA1c, a blood lipid, blood pressure, body weight, bone density, a hormone or clotting-factor
  level, a blood cell count, viral load, intraocular pressure).
- **no**: anything else, including tumour size, histology, scores, behaviour and every in-culture readout.

## 8. timing (from the Design field)

When the drug was first given relative to the disease in the model.

- **established**: after the disease, tumour or deficit was already present (dosing began once tumours were
  palpable or measurable, after arthritis or fibrosis was scored as present, in aged animals with pathology, in
  patients or their cells).
- **preventive**: before, with or within a day of the insult, implantation, infection or challenge that produces
  the disease, or before the disease would appear in an animal that develops it with age.
- **not_applicable**: nothing is dosed over time relative to an onset (a genetic association in people, a
  classifier, a biochemical or cell-free assay, cells from patients treated in culture, healthy volunteers or
  animals given an acute challenge to read a symptom).
- **not_stated**

## 9. background_therapy (from the Design field)

- **on_standard**: the drug was tested in the model together with, or after failure of, the treatment patients
  with the disease ordinarily receive.
- **alone**: the drug was tested against vehicle, placebo or no treatment, or against an active comparator, with
  no standard treatment underneath.
- **not_applicable**: nothing is dosed (a genetic association, a classifier).
- **not_stated**

## 10. duration (from the Design field)

How long the drug was given before the efficacy readout.

- **acute**: a single dose or up to 3 days.
- **short**: more than 3 days and under 4 weeks.
- **long**: 4 weeks or more.
- **not_applicable**: nothing is dosed over time (a genetic association, a classifier), or the exposure is
  lifelong by genotype.
- **not_stated**

RUBRIC END
