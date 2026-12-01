-- Index preclin.target_disease_source on record_id. The target_literature branch of preclin.evidence_subject_fact
-- (#192) looks up each reading's year with a correlated min(year) over this table (record_id = ANY of the bare and
-- the PMID-prefixed id); with only the primary key (ensembl_id, mondo_id, record_id) that is a sequential scan of
-- 245,244 rows per reading, and the report's evidence_lines step paid 919 s for the fact on 2026-11-28 (load_tables
-- 1,150 s in the full build). Asked for on issue #147 (comment 7292904029, 2026-11-30) as its own PR, outside #191.
-- Numbered 186: 185 (resolve_cant_compare) is applied from another branch.

BEGIN;
SET LOCAL lock_timeout = '3s';
CREATE INDEX target_disease_source_record_id_idx ON preclin.target_disease_source (record_id);
COMMIT;
