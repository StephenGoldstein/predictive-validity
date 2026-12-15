-- preclin.cancer_driver: the genes whose somatic mutations drive cancer, from the IntOGen compendium.

BEGIN;
SET LOCAL lock_timeout = '3s';

CREATE TABLE preclin.cancer_driver (
    symbol             text PRIMARY KEY,
    role               text NOT NULL CHECK (role IN ('activating', 'loss_of_function', 'ambiguous')),
    cancer_types       integer NOT NULL,
    max_sample_share   double precision NOT NULL,
    source_release_id  bigint NOT NULL REFERENCES preclin.evidence_source_release
);
COMMENT ON TABLE preclin.cancer_driver IS
    'One row per gene that IntOGen calls a cancer driver in at least one tumour cohort (Compendium_Cancer_Genes.tsv). Written by python -m pipeline.intogen load; a load replaces the table.';
COMMENT ON COLUMN preclin.cancer_driver.symbol IS 'The gene, as IntOGen names it (HGNC symbol).';
COMMENT ON COLUMN preclin.cancer_driver.role IS 'activating (its mutations raise the gene''s activity: an oncogene), loss_of_function (they abolish it: a tumour suppressor), or ambiguous, as IntOGen infers from the mutations'' pattern across cohorts.';
COMMENT ON COLUMN preclin.cancer_driver.cancer_types IS 'Number of cancer types in which it is a driver.';
COMMENT ON COLUMN preclin.cancer_driver.max_sample_share IS 'Largest share of a cohort''s tumours with a mutation in it, over the cohorts where it is a driver: how often it is mutated where it matters most.';
COMMENT ON COLUMN preclin.cancer_driver.source_release_id IS 'The IntOGen release read.';

COMMIT;
