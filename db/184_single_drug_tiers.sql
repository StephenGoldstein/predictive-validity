-- The single-drug labels (#197) reach every atlas disease outside oncology and infectious disease (#198, amended
-- 2026-11-30, second line): diseases whose current FDA labels act through fewer than 3 pathways join with Axis 1 only,
-- a not-comparable disease whose trials commonly report a responder rate becomes a responder disease, and one whose
-- trials report only mean changes is stored with a standardised mean difference (endpoint type mean_change, labelled
-- cant_compare). Diseases with no FDA-labelled drug get no row; the report counts them as unsolved.

BEGIN;
SET LOCAL lock_timeout = '3s';
ALTER TABLE preclin.disease_endpoint
    ADD COLUMN tier text CHECK (tier IN ('three_or_more', 'fewer_than_three')),
    ADD COLUMN conversion_decision_id bigint REFERENCES pv_evidence.llm_decision;
UPDATE preclin.disease_endpoint SET tier = 'three_or_more' WHERE status <> 'too_few_pathways';
UPDATE preclin.disease_endpoint
SET tier = 'fewer_than_three', status = 'labelled',
    reason = 'Registered in #198, 2026-11-27; dropped by #193 with 2 approved pathways (TNF, IL-17); labelled with fewer than 3 pathways since the 2026-11-30 amendment.'
WHERE status = 'too_few_pathways';
ALTER TABLE preclin.disease_endpoint ALTER COLUMN tier SET NOT NULL;
ALTER TABLE preclin.disease_endpoint
    DROP CONSTRAINT disease_endpoint_status_check,
    DROP CONSTRAINT disease_endpoint_endpoint_type_check,
    DROP CONSTRAINT disease_endpoint_check,
    ADD CONSTRAINT disease_endpoint_status_check CHECK (status IN ('labelled', 'not_comparable', 'same_patients')),
    ADD CONSTRAINT disease_endpoint_endpoint_type_check
        CHECK (endpoint_type IN ('responder', 'event', 'rate', 'mean_change')),
    ADD CONSTRAINT disease_endpoint_check
        CHECK ((status = 'labelled') = (endpoint_type IS NOT NULL AND endpoint IS NOT NULL AND weeks IS NOT NULL));

COMMENT ON TABLE preclin.disease_endpoint IS
    'One row per disease of preclin.atlas_indication outside oncology and infectious disease with a current FDA label indicated for it (preclin.label_indication), for the single-drug labels of issue #198: the 18 diseases registered by hand on 2026-11-27 (original_set), and every other such disease. report.single_target labels the rows with status labelled and counts an atlas disease without a row as unsolved with no approved drug. Original rows are the registration; the rest are written by pipeline.single_target endpoints, a run replacing them.';
COMMENT ON COLUMN preclin.disease_endpoint.status IS 'labelled: gets the labels (endpoint_type mean_change: labelled cant_compare, with a descriptive standardised mean difference); not_comparable: no shared, commonly reported responder, event or rate endpoint across its approved drugs and no mean-change scale they share (reason says why); same_patients: names the same patients as duplicate_of, which is counted in its place.';
COMMENT ON COLUMN preclin.disease_endpoint.tier IS 'three_or_more: its labelled drugs act through at least 3 distinct pathways (preclin.mechanism_pathway), and both axes are read; fewer_than_three: 1 or 2 pathways, or labelled drugs with no resolved pathway, and only Axis 1 (how solved) is read, Axis 2 being not_assessed. For an original row, its registered inclusion (hidradenitis suppurativa, dropped by #193 with 2, is fewer_than_three).';
COMMENT ON COLUMN preclin.disease_endpoint.endpoint_type IS 'responder: placebo-adjusted share of patients reaching the endpoint; event: hazard ratio of time to the event against placebo, effect 1 - HR; rate: rate ratio of attacks, relapses or exacerbations against placebo, effect 1 - RR, read like an event (no crossover, so why one drug is not enough is cant_tell); mean_change: the trials report only mean changes on the endpoint''s scale, so the disease is labelled cant_compare and its drugs'' standardised mean differences against placebo are stored as description. Null when not comparable.';
COMMENT ON COLUMN preclin.disease_endpoint.endpoint IS 'The shared endpoint the estimates are read on: the responder goal, the event, the counted episode, or for mean_change the scale whose mean change the trials compare.';
COMMENT ON COLUMN preclin.disease_endpoint.weeks IS 'The assessment window in weeks for a responder or mean_change endpoint (e.g. 12-16), "trial length" for an event or rate endpoint.';
COMMENT ON COLUMN preclin.disease_endpoint.reason IS 'Why the disease has this endpoint, or why it is not comparable or the same patients as another; for a disease the responder conversion decided, that decision''s reason; for an original row, its registration.';
COMMENT ON COLUMN preclin.disease_endpoint.llm_decision_id IS 'The decision (task disease_endpoint) behind a non-original row; null for an original row.';
COMMENT ON COLUMN preclin.disease_endpoint.conversion_decision_id IS 'For a disease the endpoint decision found not comparable, the responder conversion decision (task responder_endpoint) asked of it: whether its trials commonly report a responder or remission rate on the main scale (status labelled, endpoint_type responder), only mean changes (mean_change), or neither (status not_comparable, keeping the endpoint decision''s reason). Null otherwise.';

ALTER TABLE preclin.mechanism_response
    DROP CONSTRAINT mechanism_response_measure_check,
    DROP CONSTRAINT mechanism_response_question_check,
    DROP CONSTRAINT mechanism_response_check3,
    ADD CONSTRAINT mechanism_response_measure_check
        CHECK (measure IN ('share', 'hazard_ratio', 'odds_ratio', 'rate_ratio', 'smd')),
    ADD CONSTRAINT mechanism_response_question_check
        CHECK (question IN ('response', 'crossover', 'events', 'rates', 'smd', 'pair')),
    ADD CONSTRAINT mechanism_response_check3 CHECK (measure IN ('share', 'smd') OR estimate > 0),
    ADD CONSTRAINT mechanism_response_smd_check CHECK ((measure = 'smd') = (question = 'smd'));
COMMENT ON TABLE preclin.mechanism_response IS
    'One row per published estimate behind the labels of issue #198, for the diseases of preclin.disease_endpoint with status labelled: placebo-adjusted responder shares in patients naive to advanced therapy (question response), the same in patients who failed an earlier pathway beside the naive estimate it is divided by (crossover, diseases of tier three_or_more), event hazard ratios of single drugs and of each pathway added to the background of those before it (events), the same as rate ratios for a rate endpoint (rates), standardised mean differences against placebo for a mean_change endpoint (smd, task mean_change_effect), and for each risk factor -> outcome pair the outcome-event effect of the drug that best solves the risk factor and any Mendelian randomisation estimate (pair). Found and read by an LLM with web search and fetch (task mechanism_response, one decision per disease and question, or per pair). Written by pipeline.single_target responses; a run replaces the table, or with --diseases new the rows of every disease outside the 17 registered by hand with three or more pathways.';
COMMENT ON COLUMN preclin.mechanism_response.question IS 'Which decision the row came from: response (single drugs and multi-drug regimens in advanced-therapy-naive patients, responder diseases), crossover (prior-failure and matching naive estimates, responder diseases of tier three_or_more), events (hazard ratios, event diseases), rates (rate ratios, rate diseases), smd (standardised mean differences, mean_change diseases), pair (risk factor -> outcome read-across).';
COMMENT ON COLUMN preclin.mechanism_response.measure IS 'share: placebo-adjusted percentage points of patients reaching the endpoint (active minus placebo); hazard_ratio: against placebo or against background alone; rate_ratio: annualised rate of the counted episode against placebo or against background alone; smd: standardised mean difference (Hedges g or Cohen d) of the mean change against placebo, positive when the drug is better; odds_ratio: a Mendelian randomisation estimate per per_unit.';
COMMENT ON COLUMN preclin.mechanism_response.estimate IS 'The estimate on measure''s scale: percentage points for share (may be negative), a standardised mean difference for smd (may be negative), a ratio for hazard_ratio, rate_ratio and odds_ratio.';
COMMENT ON TABLE preclin.combination_trial IS
    'One row per randomised trial and disease of preclin.disease_endpoint with status labelled, tier three_or_more and a responder, event or rate endpoint, comparing an arm acting through two pathways with an arm acting through one of them (issue #196): a combination against monotherapy, a new pathway added to a fixed background against the background alone, or a multi-pathway drug head to head against a single-pathway one. Found and read by an LLM with web search and fetch (task combination_trial), seeded with known trials. Written by pipeline.single_target combos; a run replaces the table, or with --diseases new the rows of every disease outside the 17 registered by hand with three or more pathways.';
COMMIT;
