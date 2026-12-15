-- preclin.protein_class: each protein's best binding pocket and disorder in its AlphaFold model, and its expression
-- across tissues from the Human Protein Atlas.

BEGIN;
SET LOCAL lock_timeout = '3s';

ALTER TABLE preclin.protein_class ADD COLUMN pocket_score double precision;
ALTER TABLE preclin.protein_class ADD COLUMN disordered_fraction double precision;
ALTER TABLE preclin.protein_class ADD COLUMN max_ntpm double precision;
ALTER TABLE preclin.protein_class ADD COLUMN tissue_specificity text
    CHECK (tissue_specificity IN ('tissue_enriched', 'group_enriched', 'tissue_enhanced', 'low_specificity',
                                  'not_detected'));
ALTER TABLE preclin.protein_class ADD COLUMN alphafold_release_id bigint REFERENCES preclin.evidence_source_release;
ALTER TABLE preclin.protein_class ADD COLUMN hpa_release_id bigint REFERENCES preclin.evidence_source_release;

COMMENT ON COLUMN preclin.protein_class.pocket_score IS 'The highest fpocket druggability score (0 to 1; 0.5 or more is a druggable pocket) of any pocket in the protein''s AlphaFold model, its residues of pLDDT below 70 removed first so a pocket needs a confidently predicted fold (python -m pipeline.protein_class pockets); 0 when no pocket is found, null without a model.';
COMMENT ON COLUMN preclin.protein_class.disordered_fraction IS 'Share of the protein''s residues that AlphaFold predicts with pLDDT below 50, the usual sign of an intrinsically disordered region; null without a model.';
COMMENT ON COLUMN preclin.protein_class.max_ntpm IS 'The gene''s highest RNA expression in any tissue, in normalised transcripts per million (Human Protein Atlas tissue consensus); null when the atlas has none.';
COMMENT ON COLUMN preclin.protein_class.tissue_specificity IS 'How the gene''s expression spreads over tissues (Human Protein Atlas): tissue_enriched (at least four times higher in one tissue than any other), group_enriched (in two to five tissues), tissue_enhanced (at least four times its mean in some tissues), low_specificity, or not_detected; null when the atlas has none.';
COMMENT ON COLUMN preclin.protein_class.alphafold_release_id IS 'The AlphaFold human proteome release read.';
COMMENT ON COLUMN preclin.protein_class.hpa_release_id IS 'The Human Protein Atlas release read.';

COMMIT;
