# CTCF 0.99.17 (2026-12-26)
- All 51 objects, and corrected versions of the T2T and SCREEN objects (9 files),
  are available on Zenodo, doi:10.5281/zenodo.25668647, and linked in the README
- Add the corrected objects, `Location_Prefix` and `Zenodo_URL` columns to
  `metadata.csv`, replace the Google Drive link with Zenodo

# CTCF 0.99.16 (2026-12-25)
- Fix vignette build in Bioconductor 3.24 and later, remove the `%>%` pipe

# CTCF 0.99.15 (2026-12-25)
- Data issues documented in the README, section "Caveats": circular chromosome
  flags in T2T objects, start coordinates in SCREEN objects, descriptions and
  missing strand in CTCFBSDB objects
- Fix `make-data.R`: SCREEN 0-based starts, T2T circularity, species separation
  in CTCFBSDB data
- Fix names and descriptions of 10 mouse objects in the man pages, add
  AnnotationHub IDs to all man pages
- Fix swapped CTCFBSDB descriptions in the metadata and counts in the summary table
- Fix BED export example, use `rtracklayer::export()`
- Fix proportions of overlapping CTCF sites, now calculated on filtered data
- Replace outdated links, including the Google Drive source link
- Update DESCRIPTION, README, vignette, citation, GitHub Actions, and website

# CTCF 0.99.14 (2025-12-31)
- Remove plyranges from the vignette and Suggests

# CTCF 0.99.13 (2025-12-10)
- Fix plyranges error in the vignette

# CTCF 0.99.12 (2025-07-29)
- Add GenomeInfoDb to Suggests

# CTCF 0.99.11 (2022-12-24)
- Update README and vignette, creating IGV session XML

# CTCF 0.99.10 (2022-11-06)
- Update README and vignette, installation instructions

# CTCF 0.99.9 (2022-10-29)
- Update README and vignette

# CTCF 0.99.8 (2022-10-28)
- Update README and vignette

# CTCF 0.99.7 (2022-10-15)
- Update README and vignette: installation instructions, examples of filtering
  by p-value, merging, liftover

# CTCF 0.99.5 (2022-07-20)
- Major update
  + New 51 GRanges objects with predicted and experimental CTCF sites
    + PWM data: JASPAR, HOCOMOCO, CIS-BP, CTCFBSDB, SwissRegulon, Jolma 2013
    + Experimental/predicted data: ENCODE SCREEN, CTCFBSDB
    + Human/mouse genome assemblies, including mm39 and T2T

# CTCF 0.99.4 (2021-06-09)
- Minor fixes
  + Move AnnotationHub to Suggests
  + Remove RefManager package

# CTCF 0.99.2 (2021-06-02)
- Minor fixes
  + Remove LazyData: true
  + Remove GitHub installation instructions
  + Remove link to the Google Drive folder
  + Remove timing of vignette building
  + Add AnnotatiohHub as an imported package

# CTCF 0.99.1 (2021-05-19)
- Minor fixes
  + biocViews edits
  + metadata updated
  + dev folder and R function placeholder removed

# CTCF 0.99.0 (2021-05-08)
- Initial commit
