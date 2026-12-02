-- Resolving the single-drug labels' can't-compare diseases (#198, amended 2026-11-30, third line). A mean_change
-- disease is labelled on estimated responder shares: the share of each arm improving by at least the scale's minimal
-- clinically important difference under a normal approximation, stored as estimated response rows. A not-comparable
-- disease is resolved once more: to a main treatment goal (labelled), to mean changes only (labelled mean_change), to
-- an umbrella over separate atlas diseases (counted under them), to no controlled evidence, or kept not comparable.

BEGIN;
SET LOCAL lock_timeout = '3s';
ALTER TABLE preclin.disease_endpoint
    ADD COLUMN parts text[],
    ADD COLUMN resolution_decision_id bigint REFERENCES pv_evidence.llm_decision,
    DROP CONSTRAINT disease_endpoint_status_check,
    ADD CONSTRAINT disease_endpoint_status_check
        CHECK (status IN ('labelled', 'not_comparable', 'same_patients', 'umbrella', 'no_controlled_evidence')),
    ADD CONSTRAINT disease_endpoint_parts_check CHECK ((status = 'umbrella') = (parts IS NOT NULL));

COMMENT ON TABLE preclin.disease_endpoint IS
    'One row per disease of preclin.atlas_indication outside oncology and infectious disease with a current FDA label indicated for it (preclin.label_indication), for the single-drug labels of issue #198: the 18 diseases registered by hand on 2026-11-27 (original_set), and every other such disease. report.single_target labels the rows with status labelled, counts an atlas disease without a row as unsolved with no approved drug, a same_patients or umbrella row under the diseases it names, and a no_controlled_evidence row apart. Original rows are the registration; the rest are written by pipeline.single_target endpoints, a run replacing them.';
COMMENT ON COLUMN preclin.disease_endpoint.status IS 'labelled: gets the labels (endpoint_type mean_change: labelled on estimated responder shares where they exist, else cant_compare, with a descriptive standardised mean difference); not_comparable: no shared endpoint, main treatment goal or mean-change scale across its approved drugs (reason says why); same_patients: names the same patients as duplicate_of, which is counted in its place; umbrella: a broad term spanning separate diseases, counted under the atlas diseases in parts; no_controlled_evidence: no placebo- or standard-of-care-controlled efficacy trial of an approved drug exists, so no label.';
COMMENT ON COLUMN preclin.disease_endpoint.reason IS 'Why the disease has this endpoint, or why it is not comparable, an umbrella, without controlled evidence or the same patients as another; the reason of the decision that settled the row (endpoint, responder conversion, or resolution decision); for an original row, its registration.';
COMMENT ON COLUMN preclin.disease_endpoint.sources IS 'URLs the deciding model retrieved that support the row, from the decision that settled it (the endpoint decision''s when that decision cites none).';
COMMENT ON COLUMN preclin.disease_endpoint.parts IS 'For an umbrella row, the MONDO ids of the atlas diseases (preclin.atlas_indication) it spans and is counted under; empty when none of its parts is an atlas disease, so it is counted nowhere. Null for every other status.';
COMMENT ON COLUMN preclin.disease_endpoint.resolution_decision_id IS 'For a disease still not comparable after the responder conversion, the resolution decision (task endpoint_resolution): a main treatment goal as a responder, event or rate endpoint (status labelled), mean changes only (labelled, endpoint_type mean_change), umbrella, no_controlled_evidence, or not_comparable. Null otherwise.';

ALTER TABLE preclin.mechanism_response
    ADD COLUMN estimated boolean NOT NULL DEFAULT false,
    ADD COLUMN mcid numeric,
    ADD COLUMN mcid_source text,
    ADD COLUMN mcid_sources text[],
    ADD COLUMN arm_improvement numeric,
    ADD COLUMN arm_sd numeric,
    ADD COLUMN arm_n integer,
    ADD COLUMN placebo_improvement numeric,
    ADD COLUMN placebo_sd numeric,
    ADD COLUMN placebo_n integer,
    ADD CONSTRAINT mechanism_response_estimated_check CHECK (
        estimated = (mcid IS NOT NULL)
        AND (NOT estimated OR (question = 'response' AND measure = 'share' AND mcid > 0
                               AND mcid_source IS NOT NULL AND mcid_sources IS NOT NULL
                               AND arm_improvement IS NOT NULL AND arm_sd > 0 AND arm_n > 0
                               AND placebo_improvement IS NOT NULL AND placebo_sd > 0 AND placebo_n > 0)));
ALTER TABLE preclin.mechanism_response ALTER COLUMN estimated DROP DEFAULT;

COMMENT ON COLUMN preclin.mechanism_response.estimated IS 'True for a share estimated from mean changes (task mcid_response) for a mean_change disease: estimate is 100 x (P(drug arm improves by >= mcid) - P(placebo arm does)), each P = Phi((improvement - mcid) / sd) under a normal approximation, computed by pipeline.single_target estimated_share; false for a share or ratio the source reports.';
COMMENT ON COLUMN preclin.mechanism_response.mcid IS 'For an estimated row, the minimal clinically important within-patient improvement on the disease''s scale, in the units the mean changes are reported in (positive); null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.mcid_source IS 'For an estimated row, the publication or guidance the MCID comes from, with the text stating it; null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.mcid_sources IS 'For an estimated row, URLs the deciding model retrieved that state the MCID; null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.arm_improvement IS 'For an estimated row, the drug arm''s mean improvement from baseline on the scale (the reported mean change, sign flipped where improvement is a decrease); null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.arm_sd IS 'For an estimated row, the standard deviation of the drug arm''s change: as reported, or from its standard error (x sqrt(n)) or its 95% confidence interval (sqrt(n) x width / (2 t)); null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.arm_n IS 'For an estimated row, patients analysed in the drug arm; null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.placebo_improvement IS 'For an estimated row, the placebo arm''s mean improvement from baseline, read like arm_improvement; null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.placebo_sd IS 'For an estimated row, the standard deviation of the placebo arm''s change, derived like arm_sd; null otherwise.';
COMMENT ON COLUMN preclin.mechanism_response.placebo_n IS 'For an estimated row, patients analysed in the placebo arm; null otherwise.';
COMMENT ON TABLE preclin.mechanism_response IS
    'One row per published estimate behind the labels of issue #198, for the diseases of preclin.disease_endpoint with status labelled: placebo-adjusted responder shares in patients naive to advanced therapy (question response; for a mean_change disease, shares estimated from per-arm mean changes and the scale''s MCID, estimated true, task mcid_response), the same in patients who failed an earlier pathway beside the naive estimate it is divided by (crossover, diseases of tier three_or_more), event hazard ratios of single drugs and of each pathway added to the background of those before it (events), the same as rate ratios for a rate endpoint (rates), standardised mean differences against placebo for a mean_change endpoint (smd, task mean_change_effect), and for each risk factor -> outcome pair the outcome-event effect of the drug that best solves the risk factor and any Mendelian randomisation estimate (pair). Found and read by an LLM with web search and fetch (task mechanism_response, one decision per disease and question, or per pair). Written by pipeline.single_target responses; a run replaces the table, or with --diseases new the rows of every disease outside the 17 registered by hand with three or more pathways.';
COMMENT ON COLUMN preclin.mechanism_response.question IS 'Which decision the row came from: response (single drugs and multi-drug regimens in advanced-therapy-naive patients, responder diseases; for a mean_change disease, shares estimated from mean changes, estimated true), crossover (prior-failure and matching naive estimates, responder diseases of tier three_or_more), events (hazard ratios, event diseases), rates (rate ratios, rate diseases), smd (standardised mean differences, mean_change diseases), pair (risk factor -> outcome read-across).';
COMMIT;
