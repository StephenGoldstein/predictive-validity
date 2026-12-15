-- Who first found each gene of the inherited diseases (pipeline.gene_discovery): the first published report that
-- germline variants in the gene cause the disease, and the group that made it.

BEGIN;
SET LOCAL lock_timeout = '3s';

CREATE TABLE preclin.gene_discovery (
    mondo_id          text NOT NULL,
    symbol            text NOT NULL,
    inherited_from    text,
    pmid              text,
    year              integer NOT NULL,
    title             text NOT NULL,
    senior_author     text NOT NULL,
    institution       text NOT NULL,
    country           text NOT NULL,
    institution_type  text NOT NULL CHECK (institution_type IN ('university', 'hospital', 'government_institute',
                                                                 'nonprofit_institute', 'company', 'consortium')),
    confidence        text NOT NULL CHECK (confidence IN ('high', 'medium', 'low')),
    pubmed_check      text NOT NULL CHECK (pubmed_check IN ('gene_named', 'gene_not_named', 'year_differs',
                                                             'not_found', 'no_pmid')),
    llm_decision_id   bigint NOT NULL REFERENCES pv_evidence.llm_decision,
    method_id         text NOT NULL,
    PRIMARY KEY (mondo_id, symbol)
);
COMMENT ON TABLE preclin.gene_discovery IS
    'One row per gene curated as the cause of a disease of class monogenic or mendelian_heterogeneous (preclin.disease_class): the first published report that germline variants in the gene cause the disease, traced by task gene_discovery_source (web search) and checked against PubMed. Written by python -m pipeline.gene_discovery verify; a run replaces the table.';
COMMENT ON COLUMN preclin.gene_discovery.mondo_id IS 'The disease (MONDO).';
COMMENT ON COLUMN preclin.gene_discovery.symbol IS 'The gene (HGNC symbol).';
COMMENT ON COLUMN preclin.gene_discovery.inherited_from IS 'A MONDO subtype of this disease curated with the same gene, whose traced answer this row takes (the same discovery); null for a pair traced itself.';
COMMENT ON COLUMN preclin.gene_discovery.pmid IS 'PubMed ID of the first report; null when it has none.';
COMMENT ON COLUMN preclin.gene_discovery.year IS 'Year the first report was published, as traced.';
COMMENT ON COLUMN preclin.gene_discovery.title IS 'Title of the first report, as traced.';
COMMENT ON COLUMN preclin.gene_discovery.senior_author IS 'Last (senior) author of the first report.';
COMMENT ON COLUMN preclin.gene_discovery.institution IS 'The senior author''s institution at the time.';
COMMENT ON COLUMN preclin.gene_discovery.country IS 'The institution''s country.';
COMMENT ON COLUMN preclin.gene_discovery.institution_type IS 'university (including university medical schools and hospitals), hospital, government_institute (a national or state research institute), nonprofit_institute, company, or consortium.';
COMMENT ON COLUMN preclin.gene_discovery.confidence IS 'The tracing''s own confidence that this is the first report: high, medium or low.';
COMMENT ON COLUMN preclin.gene_discovery.pubmed_check IS 'The PubMed record of pmid: gene_named (found, year within one of the traced year, gene symbol in title or abstract), gene_not_named, year_differs, not_found, or no_pmid.';
COMMENT ON COLUMN preclin.gene_discovery.llm_decision_id IS 'The gene_discovery_source decision.';
COMMENT ON COLUMN preclin.gene_discovery.method_id IS 'The method that wrote the row (pipeline.gene_discovery METHOD).';

COMMIT;
