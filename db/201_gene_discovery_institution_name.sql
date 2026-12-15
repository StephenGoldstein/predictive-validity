-- preclin.gene_discovery: each traced institution under one standard name, so an institution's discoveries count together.

BEGIN;
SET LOCAL lock_timeout = '3s';

ALTER TABLE preclin.gene_discovery ADD COLUMN institution_name text;
COMMENT ON COLUMN preclin.gene_discovery.institution_name IS 'The institution''s standard name: its current official English name at the level of the university, independent hospital or institute, or national research agency (task gene_discovery_institution), with each country''s names merged where they are one institution (task gene_discovery_institution_merge); null before pipeline.gene_discovery institutions has run.';
COMMENT ON COLUMN preclin.gene_discovery.institution IS 'The senior author''s institution at the time, as traced (department and city included).';

COMMIT;
