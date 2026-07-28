make_maldi_image.ipynb: Converts metabolomics data into image data, selecting representative markers as image channels. Load metabolomics data in .h5ad format, specify the m/z values for the corresponding RGB channels, and generate .png image downsampled by a factor of four.

make_stereo_image.ipynb: Converts transcriptomics data into image data, selecting representative markers as image channels. Load transcriptomics data in .h5ad format, specify the gene names for the corresponding RGB channels, and generate .png image downsampled by a factor of four.

regist.ipynb: Calculates the transformation matrix between the two omics datasets via manually selected anchor points to achieve affine transformation. Load .h5ad metabolomics and transcriptomics data from adjacent sections, incorporate manually annotated anchor point tables from ImageJ, and output new registration coordinates aligning the two omics datasets, stored in the metabolomics data's .obsm['spatial_reg'].

mapping.ipynb: Aligns the spatial resolutions of both omics datasets and maps metabolomics onto the transcriptomics using 4 nearest-neighbor averaging (20um to 25um). 

test_vessal.ipynb: Assesses the overlap between the two omics datasets through manually annotated feature regions such as blood vessels.