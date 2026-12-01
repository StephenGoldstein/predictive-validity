-- A scope-new run of pipeline.single_target combos or responses replaces the rows of every disease outside the 18
-- registered by hand, not only those it reads, so a disease that has left the labelled set loses its rows (#197).

BEGIN;
SET LOCAL lock_timeout = '3s';
COMMENT ON TABLE preclin.mechanism_response IS
    'One row per published estimate behind the labels of issue #198, for the diseases of preclin.disease_endpoint with status labelled: placebo-adjusted responder shares in patients naive to advanced therapy (question response), the same in patients who failed an earlier pathway beside the naive estimate it is divided by (crossover), event hazard ratios of single drugs and of each pathway added to the background of those before it (events), the same as rate ratios for a rate endpoint (rates), and for each risk factor -> outcome pair the outcome-event effect of the drug that best solves the risk factor and any Mendelian randomisation estimate (pair). Found and read by an LLM with web search and fetch (task mechanism_response, one decision per disease and question, or per pair). Written by pipeline.single_target responses; a run replaces the table, or with --diseases new the rows of every disease outside the 18 registered by hand.';
COMMENT ON TABLE preclin.combination_trial IS
    'One row per randomised trial and disease of preclin.disease_endpoint with status labelled comparing an arm acting through two pathways with an arm acting through one of them (issue #196): a combination against monotherapy, a new pathway added to a fixed background against the background alone, or a multi-pathway drug head to head against a single-pathway one. Found and read by an LLM with web search and fetch (task combination_trial), seeded with known trials. Written by pipeline.single_target combos; a run replaces the table, or with --diseases new the rows of every disease outside the 18 registered by hand.';
COMMIT;
