-- preclin.protein_class: a DNA-binding protein is intracellular whatever minor isoform reaches the membrane.

BEGIN;
SET LOCAL lock_timeout = '3s';

COMMENT ON COLUMN preclin.protein_class.location IS 'cell_surface (in the plasma membrane by a transmembrane segment or GPI anchor), secreted (released and not membrane-bound), or intracellular (everything else, including the inner face of the plasma membrane, organelle membranes and every DNA-binding protein).';

COMMIT;
