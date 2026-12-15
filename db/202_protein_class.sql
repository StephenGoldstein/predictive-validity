-- preclin.protein_class: the family and cell location of every human protein-coding gene from UniProt, and
-- preclin.gene_disease_mechanism extended to the genes of the Mendelian diseases.

BEGIN;
SET LOCAL lock_timeout = '3s';

CREATE TABLE preclin.protein_class (
    symbol             text PRIMARY KEY,
    ensembl_id         text,
    uniprot_id         text NOT NULL,
    family             text NOT NULL CHECK (family IN ('gpcr', 'ion_channel', 'nuclear_receptor', 'kinase', 'enzyme',
                                                       'transporter', 'transcription_factor', 'receptor', 'ligand',
                                                       'other')),
    location           text NOT NULL CHECK (location IN ('cell_surface', 'secreted', 'intracellular')),
    source_release_id  bigint NOT NULL REFERENCES preclin.evidence_source_release
);
COMMENT ON TABLE preclin.protein_class IS
    'One row per HGNC protein-coding gene with a reviewed human UniProt entry: its protein family and cell location, read from UniProt''s curated keywords, EC numbers and family names alone, so they do not depend on whether a drug exists for it. Written by python -m pipeline.protein_class load; a load replaces the table.';
COMMENT ON COLUMN preclin.protein_class.symbol IS 'The gene (HGNC approved symbol).';
COMMENT ON COLUMN preclin.protein_class.ensembl_id IS 'The gene''s Ensembl ID (HGNC).';
COMMENT ON COLUMN preclin.protein_class.uniprot_id IS 'The first of the gene''s HGNC UniProt accessions that is a reviewed human entry.';
COMMENT ON COLUMN preclin.protein_class.family IS 'The first that applies of: gpcr (G-protein coupled receptor), ion_channel, nuclear_receptor (nuclear hormone receptor family), kinase, enzyme (any other protein with an EC number), transporter (a transmembrane protein with the Transport keyword), transcription_factor (DNA-binding and transcription regulation), receptor (any other receptor), ligand (hormone, cytokine or growth factor), other (scaffold, structural, adaptor and the rest).';
COMMENT ON COLUMN preclin.protein_class.location IS 'cell_surface (in the plasma membrane by a transmembrane segment or GPI anchor), secreted (released and not membrane-bound), or intracellular (everything else, including the inner face of the plasma membrane and organelle membranes).';
COMMENT ON COLUMN preclin.protein_class.source_release_id IS 'The UniProt release read.';

COMMENT ON TABLE preclin.gene_disease_mechanism IS 'How germline variation in a gene acts on a disease (pipeline.targets mechanism, drug-blind LLM): each primary drug target with each of its program diseases that has germline evidence, and each curated gene of every Mendelian disease whose gene is known.';

COMMIT;
