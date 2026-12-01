-- The single-drug labels (#197) move from 18 hand-picked diseases to every qualifying one (#198, amended 2026-11-30):
-- each FDA label's indications are mapped to every atlas disease outside oncology and infectious disease, and the
-- diseases to label, with their endpoints, become a table. A third endpoint type, rate (rate ratio of attacks,
-- relapses or exacerbations), joins responder and event.

BEGIN;
SET LOCAL lock_timeout = '3s';
CREATE TABLE preclin.disease_endpoint (
    mondo_id        text PRIMARY KEY,
    disease         text NOT NULL,
    original_set    boolean NOT NULL,
    status          text NOT NULL CHECK (status IN ('labelled', 'not_comparable', 'same_patients', 'too_few_pathways')),
    endpoint_type   text CHECK (endpoint_type IN ('responder', 'event', 'rate')),
    endpoint        text,
    weeks           text,
    reason          text NOT NULL,
    duplicate_of    text REFERENCES preclin.disease_endpoint,
    sources         text[] NOT NULL DEFAULT '{}',
    llm_decision_id bigint REFERENCES pv_evidence.llm_decision,
    CHECK ((status = 'labelled') = (endpoint_type IS NOT NULL AND endpoint IS NOT NULL AND weeks IS NOT NULL)
           OR status = 'too_few_pathways'),
    CHECK ((status = 'same_patients') = (duplicate_of IS NOT NULL)),
    CHECK (original_set OR llm_decision_id IS NOT NULL)
);
COMMENT ON TABLE preclin.disease_endpoint IS
    'One row per disease the single-drug labels of issue #198 consider: the 18 diseases registered by hand on 2026-11-27 (original_set), and every other disease of preclin.atlas_indication outside oncology and infectious disease whose current FDA labels (preclin.label_indication) act through at least 3 distinct pathways (preclin.mechanism_pathway). report.single_target labels the rows with status labelled. Original rows are the registration; the rest are written by pipeline.single_target endpoints, a run replacing them.';
COMMENT ON COLUMN preclin.disease_endpoint.mondo_id IS 'The disease: preclin.atlas_indication.mondo_id (after the atlas merge rules).';
COMMENT ON COLUMN preclin.disease_endpoint.disease IS 'Its name as the estimate prompts give it.';
COMMENT ON COLUMN preclin.disease_endpoint.original_set IS 'True for the 18 diseases registered by hand in #198; they keep their registered endpoints and inclusion.';
COMMENT ON COLUMN preclin.disease_endpoint.status IS 'labelled: gets both labels; not_comparable: no shared, commonly reported responder, event or rate endpoint across its approved drugs (reason says why); same_patients: names the same patients as duplicate_of, which is labelled in its place; too_few_pathways: an original disease #193 dropped under the 3-pathway rule (hidradenitis suppurativa).';
COMMENT ON COLUMN preclin.disease_endpoint.endpoint_type IS 'responder: placebo-adjusted share of patients reaching the endpoint; event: hazard ratio of time to the event against placebo, effect 1 - HR; rate: rate ratio of attacks, relapses or exacerbations against placebo, effect 1 - RR, read like an event (no crossover, so why one drug is not enough is cant_tell). Null when not comparable.';
COMMENT ON COLUMN preclin.disease_endpoint.endpoint IS 'The shared endpoint the estimates are read on: the responder goal, the event, or the counted episode.';
COMMENT ON COLUMN preclin.disease_endpoint.weeks IS 'The assessment window in weeks for a responder endpoint (e.g. 12-16), "trial length" for an event or rate endpoint.';
COMMENT ON COLUMN preclin.disease_endpoint.reason IS 'Why the disease has this endpoint, or why it is not comparable or the same patients as another; for an original row, its registration.';
COMMENT ON COLUMN preclin.disease_endpoint.duplicate_of IS 'For status same_patients, the disease labelled in its place: an original disease when one is in the group, else the group''s disease with the most approved pathways.';
COMMENT ON COLUMN preclin.disease_endpoint.sources IS 'URLs the endpoint decision retrieved and cites (web search and fetch); empty for an original row.';
COMMENT ON COLUMN preclin.disease_endpoint.llm_decision_id IS 'The decision (task disease_endpoint) behind a non-original row; null for an original row.';

INSERT INTO preclin.disease_endpoint (mondo_id, disease, original_set, status, endpoint_type, endpoint, weeks, reason)
VALUES
    ('MONDO:0005083', 'psoriasis', true, 'labelled', 'responder', 'PASI 90', '12-16', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0011849', 'psoriatic arthritis', true, 'labelled', 'responder', 'ACR50', '12-24', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0008383', 'rheumatoid arthritis', true, 'labelled', 'responder', 'ACR50', '12-24', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005306', 'ankylosing spondylitis', true, 'labelled', 'responder', 'ASAS40', '12-16', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005101', 'ulcerative colitis', true, 'labelled', 'responder', 'clinical remission (modified Mayo score)', '6-12', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005011', 'Crohn disease', true, 'labelled', 'responder', 'clinical remission (CDAI < 150 or PRO2)', '6-12', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0004980', 'atopic eczema', true, 'labelled', 'responder', 'EASI-75', '12-16', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0006559', 'hidradenitis suppurativa', true, 'too_few_pathways', 'responder', 'HiSCR50', '12-16', 'Registered in #198, 2026-11-27; dropped by #193 with 2 approved pathways (TNF, IL-17).'),
    ('MONDO:0011122', 'obesity', true, 'labelled', 'responder', 'weight loss of 15% or more', '52-72', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005148', 'type 2 diabetes mellitus', true, 'labelled', 'responder', 'HbA1c below 7%', '24-52', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005277', 'migraine', true, 'labelled', 'responder', '50% or greater reduction in monthly migraine days', '12', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0021187', 'hyperlipidemia', true, 'labelled', 'responder', 'LDL cholesterol below 70 mg/dL', '12-24', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0001134', 'essential hypertension', true, 'labelled', 'responder', 'blood pressure below 130/80 mmHg', '8-12', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005252', 'heart failure', true, 'labelled', 'event', 'cardiovascular death or heart failure hospitalisation', 'trial length', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005010', 'coronary artery disease', true, 'labelled', 'event', 'major adverse cardiovascular events', 'trial length', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0005300', 'chronic kidney disease', true, 'labelled', 'event', 'kidney composite (sustained eGFR decline, kidney failure, renal or cardiovascular death)', 'trial length', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0004981', 'atrial fibrillation', true, 'labelled', 'event', 'stroke or systemic embolism', 'trial length', 'Registered in #198, 2026-11-27.'),
    ('MONDO:0015924', 'pulmonary arterial hypertension', true, 'labelled', 'event', 'clinical worsening or death', 'trial length', 'Registered in #198, 2026-11-27.');

COMMENT ON TABLE preclin.label_indication IS
    'One row per current FDA label (preclin.fda_label) and disease of preclin.atlas_indication outside oncology and infectious disease that the label''s Indications and Usage section treats or prevents. A label indicated for none has no row. Written by pipeline.single_target indications; a run replaces the table.';
COMMENT ON COLUMN preclin.label_indication.mondo_id IS 'The atlas disease (preclin.atlas_indication.mondo_id): the label treats it, or for a disease defined by events reduces those events (a statin reducing myocardial infarction counts for coronary artery disease; an anticoagulant reducing stroke in nonvalvular atrial fibrillation counts for atrial fibrillation).';

ALTER TABLE preclin.mechanism_response DROP CONSTRAINT mechanism_response_measure_check;
ALTER TABLE preclin.mechanism_response ADD CONSTRAINT mechanism_response_measure_check
    CHECK (measure IN ('share', 'hazard_ratio', 'odds_ratio', 'rate_ratio'));
ALTER TABLE preclin.mechanism_response DROP CONSTRAINT mechanism_response_question_check;
ALTER TABLE preclin.mechanism_response ADD CONSTRAINT mechanism_response_question_check
    CHECK (question IN ('response', 'crossover', 'events', 'rates', 'pair'));
COMMENT ON TABLE preclin.mechanism_response IS
    'One row per published estimate behind the labels of issue #198, for the diseases of preclin.disease_endpoint with status labelled: placebo-adjusted responder shares in patients naive to advanced therapy (question response), the same in patients who failed an earlier pathway beside the naive estimate it is divided by (crossover), event hazard ratios of single drugs and of each pathway added to the background of those before it (events), the same as rate ratios for a rate endpoint (rates), and for each risk factor -> outcome pair the outcome-event effect of the drug that best solves the risk factor and any Mendelian randomisation estimate (pair). Found and read by an LLM with web search and fetch (task mechanism_response, one decision per disease and question, or per pair). Written by pipeline.single_target responses; a run replaces the rows of the diseases it reads.';
COMMENT ON COLUMN preclin.mechanism_response.question IS 'Which decision the row came from: response (single drugs and multi-drug regimens in advanced-therapy-naive patients, responder diseases), crossover (prior-failure and matching naive estimates, responder diseases), events (hazard ratios, event diseases), rates (rate ratios, rate diseases), pair (risk factor -> outcome read-across).';
COMMENT ON COLUMN preclin.mechanism_response.measure IS 'share: placebo-adjusted percentage points of patients reaching the endpoint (active minus placebo); hazard_ratio: against placebo or against background alone; rate_ratio: annualised rate of the counted episode against placebo or against background alone; odds_ratio: a Mendelian randomisation estimate per per_unit.';
COMMENT ON COLUMN preclin.mechanism_response.stack_position IS 'For an events or rates row, its place in the disease''s best stack: position 1 is a pathway against placebo, position k a pathway added to the background of positions 1..k-1; the stack''s reduction is 1 minus the product of their ratios (pipeline.single_target.stacked_rrr). Null when the row is not in the stack.';
COMMENT ON COLUMN preclin.mechanism_response.estimate IS 'The estimate on measure''s scale: percentage points for share (may be negative), a ratio for hazard_ratio, rate_ratio and odds_ratio.';
COMMENT ON COLUMN preclin.mechanism_response.trial_weeks IS 'For a share, the week the endpoint was assessed; for a hazard or rate ratio, the trial''s median follow-up (or treatment period) in weeks; null for a Mendelian randomisation estimate or when not reported.';

ALTER TABLE preclin.combination_trial DROP CONSTRAINT combination_trial_effect_measure_check;
ALTER TABLE preclin.combination_trial ADD CONSTRAINT combination_trial_effect_measure_check
    CHECK (effect_measure IN ('risk_difference', 'hazard_ratio', 'rate_ratio', 'mean_difference', 'other'));
COMMENT ON TABLE preclin.combination_trial IS
    'One row per randomised trial and disease of preclin.disease_endpoint with status labelled comparing an arm acting through two pathways with an arm acting through one of them (issue #196): a combination against monotherapy, a new pathway added to a fixed background against the background alone, or a multi-pathway drug head to head against a single-pathway one. Found and read by an LLM with web search and fetch (task combination_trial), seeded with known trials. Written by pipeline.single_target combos; a run replaces the rows of the diseases it reads.';
COMMENT ON COLUMN preclin.combination_trial.mondo_id IS 'The disease (preclin.disease_endpoint.mondo_id) the trial was run in.';
COMMIT;
