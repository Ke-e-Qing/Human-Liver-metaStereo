##Human-Liver-metaStereo

Code for the paired spatial transcriptomic (Stereo-seq) and spatial metabolomic (MALDI-2 mass spectrometry imaging) analysis in:

> **Spatial metabolic niches shape human hepatobiliary development** (manuscript)

## Contents

```
code-metaStereo/
├── 1. Stereo-seq/
│   └── 1.1 data integration/
│       └── Fetal_integrate_16_samples_Harmony.ipynb     # Harmony integration of bin50 Stereo-seq sections
├── 2. MALDI-2/
│   ├── 2.1 Peak picking and metabolite annotation/
│   │   └── 251014 dev_data.html                          # peak picking and annotation (R notebook report)
│   └── 2.2 Quantified peak identification/
│       ├── 2.2.1 Theoretical C13 value calculation/
│       │   └── 01_calc_theoretical_c13.R
│       ├── 2.2.2 Peak picking including C13 feature/
│       │   └── 02_peak_picking_and_merge.R
│       └── 2.2.3 Matching between detected and theoretical C13 value/
│           └── 03_match_c13_features.R
└── 3. Spatial registration/
    ├── 3.1 Image registration/
    │   ├── make_maldi_image.ipynb
    │   ├── make_stereo_image.ipynb
    │   ├── regist.ipynb
    │   ├── mapping.ipynb
    │   ├── test_vessal.ipynb
    │   └── readme.txt
    └── 3.2 Transformed MSI data integration/
        └── MSI_seurat_integration.R
```

- **1. Stereo-seq** — integration of Stereo-seq bin50 sections with Harmony.
- **2. MALDI-2** — peak picking, ¹³C de-isotoping and metabolite annotation (run order 2.1 → 2.2.1 → 2.2.2 → 2.2.3).
- **3. Spatial registration** — image conversion, affine registration from ImageJ landmarks, MSI→Stereo-seq mapping (20 µm → 25 µm) and MSI clustering.

## License

MIT
