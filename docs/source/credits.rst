Credits
=======

.. _ref-license:

License
-------

This project is licensed under the MIT License, a permissive license that allows use, modification, and distribution (including commercially), provided the copyright notice and license text are retained.

See the `LICENSE <https://github.com/cahnlab/EPICC/blob/main/LICENSE>`__ file for full details.

.. _ref-citation:

Citation
--------

Until EPICC (formerly the Epigenetic Button) is published under its own name, if you use it in your research, please cite::

  Cahn, J., Regulski, M., Lynn, J. et al. MaizeCODE reveals bi-directionally expressed enhancers that harbor molecular signatures of maize domestication. Nat Commun 15, 10854 (2024). https://doi.org/10.1038/s41467-024-55195-w

.. _ref-contributing:

Contributing
------------

Contributions are welcome! Please feel free to submit a Pull Request to the `EPICC GitHub repository <https://github.com/cahnlab/EPICC>`__. :doc:`development` explains how to set up, test and submit a change.

References
----------

EPICC is a combination of great tools developed by others. Please cite the ones your analysis used.

Workflow and environments
^^^^^^^^^^^^^^^^^^^^^^^^^

- `Snakemake <https://snakemake.readthedocs.io/>`__: Mölder et al. 2021, F1000Research, `doi:10.12688/f1000research.29032.2 <https://doi.org/10.12688/f1000research.29032.2>`__
- `Conda <https://docs.conda.io/>`__
- `Python <https://www.python.org/>`__
- `R <https://www.r-project.org/>`__
- `Bioconductor <https://bioconductor.org/>`__

Data download and read processing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- `SRA Toolkit <https://github.com/ncbi/sra-tools>`__
- `NCBI Datasets <https://www.ncbi.nlm.nih.gov/datasets/>`__: O'Leary et al. 2024, Scientific Data, `doi:10.1038/s41597-024-03571-y <https://doi.org/10.1038/s41597-024-03571-y>`__
- `fastp <https://github.com/OpenGene/fastp>`__: Chen et al. 2018, Bioinformatics, `doi:10.1093/bioinformatics/bty560 <https://doi.org/10.1093/bioinformatics/bty560>`__
- `FastQC <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>`__
- `SeqKit <https://bioinf.shenwei.me/seqkit/>`__: Shen et al. 2016, PLOS ONE, `doi:10.1371/journal.pone.0163962 <https://doi.org/10.1371/journal.pone.0163962>`__
- `pigz <https://zlib.net/pigz/>`__

Alignment and genome files
^^^^^^^^^^^^^^^^^^^^^^^^^^

- `Bowtie2 <https://bowtie-bio.sourceforge.net/bowtie2/index.shtml>`__: Langmead and Salzberg 2012, Nature Methods, `doi:10.1038/nmeth.1923 <https://doi.org/10.1038/nmeth.1923>`__
- `Bowtie (used by ShortStack) <https://bowtie-bio.sourceforge.net/index.shtml>`__: Langmead et al. 2009, Genome Biology, `doi:10.1186/gb-2009-10-3-r25 <https://doi.org/10.1186/gb-2009-10-3-r25>`__
- `Chromap <https://github.com/haowenz/chromap>`__: Zhang et al. 2021, Nature Communications, `doi:10.1038/s41467-021-26865-w <https://doi.org/10.1038/s41467-021-26865-w>`__
- `STAR <https://github.com/alexdobin/STAR>`__: Dobin et al. 2013, Bioinformatics, `doi:10.1093/bioinformatics/bts635 <https://doi.org/10.1093/bioinformatics/bts635>`__
- `Bismark <https://github.com/FelixKrueger/Bismark>`__: Krueger and Andrews 2011, Bioinformatics, `doi:10.1093/bioinformatics/btr167 <https://doi.org/10.1093/bioinformatics/btr167>`__
- `mm2-plus <https://github.com/at-cg/mm2-plus>`__: an accelerated minimap2: Li 2018, Bioinformatics, `doi:10.1093/bioinformatics/bty191 <https://doi.org/10.1093/bioinformatics/bty191>`__
- `Samtools and HTSlib <https://www.htslib.org/>`__: Danecek et al. 2021, GigaScience, `doi:10.1093/gigascience/giab008 <https://doi.org/10.1093/gigascience/giab008>`__
- `pysam <https://github.com/pysam-developers/pysam>`__
- `bedtools <https://bedtools.readthedocs.io/>`__: Quinlan and Hall 2010, Bioinformatics, `doi:10.1093/bioinformatics/btq033 <https://doi.org/10.1093/bioinformatics/btq033>`__
- `gffread <https://github.com/gpertea/gffread>`__: Pertea and Pertea 2020, F1000Research, `doi:10.12688/f1000research.23297.2 <https://doi.org/10.12688/f1000research.23297.2>`__
- `UCSC Genome Browser utilities (kent) <https://github.com/ucscGenomeBrowser/kent>`__: Kent et al. 2010, Bioinformatics, `doi:10.1093/bioinformatics/btq351 <https://doi.org/10.1093/bioinformatics/btq351>`__

ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- `deepTools <https://deeptools.readthedocs.io/>`__: Ramírez et al. 2016, Nucleic Acids Research, `doi:10.1093/nar/gkw257 <https://doi.org/10.1093/nar/gkw257>`__
- `MACS2 <https://github.com/macs3-project/MACS>`__: Zhang et al. 2008, Genome Biology, `doi:10.1186/gb-2008-9-9-r137 <https://doi.org/10.1186/gb-2008-9-9-r137>`__
- `SEACR <https://github.com/FredHutch/SEACR>`__: Meers et al. 2019, Epigenetics & Chromatin, `doi:10.1186/s13072-019-0287-4 <https://doi.org/10.1186/s13072-019-0287-4>`__
- `epic2 <https://github.com/biocore-ntnu/epic2>`__: Stovner and Sætrom 2019, Bioinformatics, `doi:10.1093/bioinformatics/btz232 <https://doi.org/10.1093/bioinformatics/btz232>`__
- `MAnorm <https://github.com/shao-lab/MAnorm>`__: Shao et al. 2012, Genome Biology, `doi:10.1186/gb-2012-13-3-r16 <https://doi.org/10.1186/gb-2012-13-3-r16>`__
- `IDR <https://github.com/nboley/idr>`__: Li et al. 2011, Annals of Applied Statistics, `doi:10.1214/11-AOAS466 <https://doi.org/10.1214/11-AOAS466>`__
- `The MEME Suite (MEME-ChIP, Tomtom) <https://meme-suite.org/>`__: Bailey et al. 2015, Nucleic Acids Research, `doi:10.1093/nar/gkv416 <https://doi.org/10.1093/nar/gkv416>`__
- `MEME-ChIP <https://meme-suite.org/meme/doc/meme-chip.html>`__: Machanick and Bailey 2011, Bioinformatics, `doi:10.1093/bioinformatics/btr189 <https://doi.org/10.1093/bioinformatics/btr189>`__
- `Tomtom <https://meme-suite.org/meme/doc/tomtom.html>`__: Gupta et al. 2007, Genome Biology, `doi:10.1186/gb-2007-8-2-r24 <https://doi.org/10.1186/gb-2007-8-2-r24>`__
- `JASPAR (motif database) <https://jaspar.elixir.no/>`__: Ovek Baydar et al. 2026, Nucleic Acids Research, `doi:10.1093/nar/gkaf1209 <https://doi.org/10.1093/nar/gkaf1209>`__

RNA-seq and small RNA-seq
^^^^^^^^^^^^^^^^^^^^^^^^^

- `featureCounts (Subread) <https://subread.sourceforge.net/>`__: Liao et al. 2014, Bioinformatics, `doi:10.1093/bioinformatics/btt656 <https://doi.org/10.1093/bioinformatics/btt656>`__
- `edgeR <https://bioconductor.org/packages/edgeR/>`__: Chen et al. 2025, Nucleic Acids Research, `doi:10.1093/nar/gkaf018 <https://doi.org/10.1093/nar/gkaf018>`__
- `limma <https://bioconductor.org/packages/limma/>`__: Ritchie et al. 2015, Nucleic Acids Research, `doi:10.1093/nar/gkv007 <https://doi.org/10.1093/nar/gkv007>`__
- `topGO <https://bioconductor.org/packages/topGO/>`__
- `AnnotationForge <https://bioconductor.org/packages/AnnotationForge/>`__
- `rrvgo <https://bioconductor.org/packages/rrvgo/>`__: Sayols 2023, microPublication Biology, `doi:10.17912/micropub.biology.000811 <https://doi.org/10.17912/micropub.biology.000811>`__
- `ShortStack <https://github.com/MikeAxtell/ShortStack>`__: Axtell 2013, RNA, `doi:10.1261/rna.035279.112 <https://doi.org/10.1261/rna.035279.112>`__
- `ShortTracks <https://github.com/MikeAxtell/ShortTracks>`__
- `strucVis <https://github.com/MikeAxtell/strucVis>`__
- `Infernal <http://eddylab.org/infernal/>`__: Nawrocki and Eddy 2013, Bioinformatics, `doi:10.1093/bioinformatics/btt509 <https://doi.org/10.1093/bioinformatics/btt509>`__
- `Rfam (structural RNA families) <https://rfam.org/>`__: Ontiveros-Palacios et al. 2025, Nucleic Acids Research, `doi:10.1093/nar/gkae1023 <https://doi.org/10.1093/nar/gkae1023>`__

DNA methylation
^^^^^^^^^^^^^^^

- `modkit <https://github.com/nanoporetech/modkit>`__
- `metilene <https://bioconda.github.io/recipes/metilene/README.html>`__: Jühling et al. 2016, Genome Research, `doi:10.1101/gr.196394.115 <https://doi.org/10.1101/gr.196394.115>`__
- `DMRcaller <https://bioconductor.org/packages/DMRcaller/>`__: Catoni et al. 2018, Nucleic Acids Research, `doi:10.1093/nar/gky602 <https://doi.org/10.1093/nar/gky602>`__
- `BiocParallel <https://bioconductor.org/packages/BiocParallel/>`__
- `GenomicRanges <https://bioconductor.org/packages/GenomicRanges/>`__: Lawrence et al. 2013, PLoS Computational Biology, `doi:10.1371/journal.pcbi.1003118 <https://doi.org/10.1371/journal.pcbi.1003118>`__

Plots
^^^^^

- `ggplot2 <https://ggplot2.tidyverse.org/>`__
- `ComplexHeatmap <https://bioconductor.org/packages/ComplexHeatmap/>`__: Gu et al. 2016, Bioinformatics, `doi:10.1093/bioinformatics/btw313 <https://doi.org/10.1093/bioinformatics/btw313>`__
- `ComplexUpset <https://krassowski.github.io/complex-upset/>`__: after UpSet: Lex et al. 2014, IEEE TVCG, `doi:10.1109/TVCG.2014.2346248 <https://doi.org/10.1109/TVCG.2014.2346248>`__
- `Gviz <https://bioconductor.org/packages/Gviz/>`__: Hahne and Ivanek 2016, Methods in Molecular Biology, `doi:10.1007/978-1-4939-3578-9_16 <https://doi.org/10.1007/978-1-4939-3578-9_16>`__
- `rtracklayer <https://bioconductor.org/packages/rtracklayer/>`__: Lawrence et al. 2009, Bioinformatics, `doi:10.1093/bioinformatics/btp328 <https://doi.org/10.1093/bioinformatics/btp328>`__
- `GenomicFeatures <https://bioconductor.org/packages/GenomicFeatures/>`__
- `txdbmaker <https://bioconductor.org/packages/txdbmaker/>`__
- `patchwork <https://cran.r-project.org/package=patchwork>`__
- `cowplot <https://wilkelab.org/cowplot/>`__
- `Poppler (pdfunite) <https://poppler.freedesktop.org/>`__

Python packages used throughout: `pandas <https://pandas.pydata.org/>`__ and `PyYAML <https://pyyaml.org/>`__.

R packages used throughout: `dplyr <https://dplyr.tidyverse.org/>`__, `tidyr <https://tidyr.tidyverse.org/>`__, `purrr <https://purrr.tidyverse.org/>`__, `stringr <https://stringr.tidyverse.org/>`__, `data.table <https://rdatatable.gitlab.io/data.table/>`__, `jsonlite <https://cran.r-project.org/package=jsonlite>`__, `scales <https://scales.r-lib.org/>`__, `RColorBrewer <https://cran.r-project.org/package=RColorBrewer>`__ and `gplots <https://cran.r-project.org/package=gplots>`__.

.. _ref-figure-data:

Data shown in this documentation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The example figures of :doc:`output` come from EPICC runs on published data. The line under each figure names the study its data come from (the MEME screenshot has none: it is from an earlier run).

*Arabidopsis thaliana* (figures with ``suvhs`` or ``ColCEN`` in their name):

- ChIP-seq, RNA-seq and WGBS of the wild type and the *suvh1 suvh3* mutant (``suvh1_3``): Cahn et al. 2024, Genome Research, `doi:10.1101/gr.279379.124 <https://doi.org/10.1101/gr.279379.124>`__ (data: `PRJNA1065964 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1065964>`__)
- WGBS of the *rdd* mutant: Stroud et al. 2013, Cell, `doi:10.1016/j.cell.2012.10.054 <https://doi.org/10.1016/j.cell.2012.10.054>`__ (data: `PRJNA172021 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA172021>`__)
- WGBS of the *ros1* mutant: Xiao et al. 2019, Journal of Integrative Plant Biology, `doi:10.1111/jipb.12768 <https://doi.org/10.1111/jipb.12768>`__ (data: `PRJNA512882 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA512882>`__)
- Small RNA-seq of the wild type and the *polIV* and *polV* mutants: Choudury et al. 2019, The Plant Cell, `doi:10.1105/tpc.18.00624 <https://doi.org/10.1105/tpc.18.00624>`__ (data: `PRJNA486517 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA486517>`__)
- Genome: `Col-CEN <https://github.com/schatzlab/Col-CEN>`__ (``ColCEN``): Naish et al. 2021, Science, `doi:10.1126/science.abi7489 <https://doi.org/10.1126/science.abi7489>`__

*Nematostella vectensis*, a sea anemone (figures with ``nvec`` in their name):

- EM-seq, ATAC-seq, RNA-seq and nanopore methylation (dmC), with and without GSK-3484862, a drug that lowers DNA methylation: Xu et al. 2026, Nature Ecology & Evolution, `doi:10.1038/s41559-026-03090-6 <https://doi.org/10.1038/s41559-026-03090-6>`__ (data: `PRJNA1320626 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1320626>`__)
- ChIP-seq of histone marks: Schwaiger et al. 2014, Genome Research, `doi:10.1101/gr.162529.113 <https://doi.org/10.1101/gr.162529.113>`__ (data: `PRJNA200689 <https://www.ncbi.nlm.nih.gov/bioproject/PRJNA200689>`__)
- Genome: `jaNemVect1.1 <https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_932526225.1/>`__ (GCF_932526225.1)

Acknowledgements
----------------

In addition to all the contributors to the development of the pipeline, special thanks to the members of the Martienssen lab for their support and help, to Thomas Dahl for the EPICC logo, and to Howard Hughes Medical Institute and Cold Spring Harbor Laboratory for funding and computational resources.
