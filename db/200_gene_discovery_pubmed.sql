-- preclin.gene_discovery: each traced paper is found in PubMed by title, since a traced PMID can point to another paper.

BEGIN;
SET LOCAL lock_timeout = '3s';

DELETE FROM preclin.gene_discovery;
ALTER TABLE preclin.gene_discovery DROP COLUMN pubmed_check;
ALTER TABLE preclin.gene_discovery ADD COLUMN traced_pmid text;
ALTER TABLE preclin.gene_discovery ADD COLUMN pmid_check text NOT NULL
    CHECK (pmid_check IN ('traced', 'corrected', 'unresolved'));
ALTER TABLE preclin.gene_discovery ADD COLUMN gene_named boolean;

COMMENT ON COLUMN preclin.gene_discovery.pmid IS 'PubMed ID of the first report as found in PubMed (pmid_check); null when unresolved.';
COMMENT ON COLUMN preclin.gene_discovery.traced_pmid IS 'The PMID the tracing gave, which can point to another paper; null when it gave none.';
COMMENT ON COLUMN preclin.gene_discovery.pmid_check IS 'traced (PubMed''s title for traced_pmid matches the traced title), corrected (it does not, and a PubMed title search found the traced paper under pmid), or unresolved (no PubMed record matches the traced title).';
COMMENT ON COLUMN preclin.gene_discovery.gene_named IS 'Whether the PubMed title or abstract of pmid names the gene by its symbol, a previous symbol, an alias or its full name (HGNC); null when unresolved. A paper that names only the protein (filamin B, E-cadherin) is false.';
COMMENT ON COLUMN preclin.gene_discovery.year IS 'Year of the first report: PubMed''s year for pmid, else the traced year.';
COMMENT ON COLUMN preclin.gene_discovery.title IS 'Title of the first report: PubMed''s title for pmid, else the traced title.';

COMMIT;
