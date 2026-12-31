==================
Help - GO and Rfam
==================

.. _ref-help-go-analysis:

Gene Ontology analysis
======================

How to prepare the files EPICC needs to run a Gene Ontology (GO) analysis on a new genome.

EPICC builds the GO database of each genome itself, the first time it needs it. It needs two files, set in the genome's entry of the options file: ``gaf_file``, which links genes to GO terms, and ``gene_info_file``, which describes the genes. Both files are provided in the ``data/`` folder for Arabidopsis thaliana (ColCEN). For another genome, create them as described below.

Overview
++++++++

1. Create the GO annotation file (``gaf_file``).
2. Create the gene information file (``gene_info_file``).
3. Check that the gene IDs of the two files match the gene IDs of your GFF file.
4. Add both files to the genome's entry in the options file, and set ``GO: true``.

EPICC then builds the database during the run, and runs the GO analysis on the differentially expressed genes. The ``genus`` and ``species`` of the genome must be set, since they name the database (see below).

Gene IDs
++++++++

The GO analysis matches genes by their ID, the ``GID``. It must be the same in the three places it appears:

- the ``ID=`` attribute of the ``gene`` lines of the genome's GFF file (a ``gene:`` prefix is ignored), for example ``AT1G01010`` or ``Zm00001eb000010``;
- the first column of the ``gaf_file``;
- the ``GID`` column of the ``gene_info_file``.

Genes whose IDs do not match are left out of the analysis, so check them (step 3).

Step 1: the GO annotation file (``gaf_file``)
+++++++++++++++++++++++++++++++++++++++++++++

This file lists the GO terms of each gene, one line per gene and term. EPICC reads it as a tab-separated file without a header, and uses only three of its columns:

- column 1: the gene ID (``GID``);
- column 6: the GO term (e.g. ``GO:0006355``);
- column 10: the evidence code (e.g. ``IEA``).

The other columns can hold anything, or be empty. This is the layout of TAIR's GO annotation file for Arabidopsis (``ATH_GO_GOSLIM.txt``):

.. code-block:: text

   AT1G01010  locus:2200935  AT1G01010  acts upstream of or within  regulation of DNA-templated transcription  GO:0006355  7461  P  other metabolic processes  ISS  ...

EPICC's own ``data/ColCEN_infoGO.tab.gz`` was made from that file, with only the three columns filled in.

The commands below write in a folder named ``data``. Make it first, in the folder you start ``epicc`` from (a clone already has it):

.. code-block:: bash

   mkdir -p data

GO annotations can be downloaded from the `Gene Ontology <https://geneontology.org/docs/download-go-annotations/>`__, from NCBI, or from a community resource for your species (e.g. `TAIR <https://www.arabidopsis.org/>`__ for Arabidopsis, `MaizeGDB <https://www.maizegdb.org/>`__ for maize).

Most of them come in the standard GAF format, which has the gene ID in column 2, the GO term in column 5 and the evidence code in column 7, and comment lines starting with ``!``. Convert such a file to the layout EPICC reads with:

.. code-block:: bash

   zcat annotations.gaf.gz | awk -F'\t' -v OFS='\t' '!/^!/ {print $2,"","","","",$5,"","","",$7}' > data/MyGenome_infoGO.tab

Use ``cat`` instead of ``zcat`` if the file is not gzipped. In a standard GAF file, column 2 is the ID used by the database the file comes from. If it is not the gene ID of your GFF file (for example a UniProt accession), column 3 (the gene symbol) or the last column sometimes is: print that column instead of ``$2``.

Step 2: the gene information file (``gene_info_file``)
++++++++++++++++++++++++++++++++++++++++++++++++++++++

This file lists the genes of the genome. It is a tab-separated file with a header line and six columns:

.. code-block:: text

   Chr    Start  End    GID        Type                 Description
   Chr1   7488   9757   AT1G01010  protein_coding_gene  AT1G01010

``Chr``, ``Start`` and ``End`` are the gene's position, ``GID`` its ID, ``Type`` its kind of gene (e.g. ``protein_coding``, ``tRNA``), and ``Description`` a name or short description (the gene ID if there is none). Every gene of the genome should be listed, not only those with a GO term.

It can be made from the genome's GFF file. This command takes each ``gene`` line, reads its ``ID=`` (without a ``gene:`` prefix), its type (``biotype``, ``gene_biotype`` or ``so_term_name``) and its ``Name`` when they are present, and writes one line per gene:

.. code-block:: bash

   printf "Chr\tStart\tEnd\tGID\tType\tDescription\n" > data/MyGenome_genes_info.tab
   zcat genes.gff3.gz | awk -F'\t' -v OFS='\t' '$3=="gene" {
     id=""; type="gene"; desc=""
     n=split($9, attr, ";")
     for (i=1; i<=n; i++) {
       split(attr[i], kv, "=")
       if (kv[1]=="ID") id=kv[2]
       if (kv[1]=="biotype" || kv[1]=="gene_biotype" || kv[1]=="so_term_name") type=kv[2]
       if (kv[1]=="Name") desc=kv[2]
     }
     sub(/^gene:/, "", id)
     if (desc=="") desc=id
     print $1, $4-1, $5, id, type, desc
   }' >> data/MyGenome_genes_info.tab

Use ``cat`` instead of ``zcat`` if the GFF file is not gzipped, and check a few lines of the result: GFF files differ in the attributes they use.

Step 3: check the gene IDs
++++++++++++++++++++++++++

Count the genes that have a GO term and are found in the gene information file:

.. code-block:: bash

   cut -f1 data/MyGenome_infoGO.tab | sort -u > go_genes.txt
   tail -n +2 data/MyGenome_genes_info.tab | cut -f4 | sort -u > all_genes.txt
   comm -12 go_genes.txt all_genes.txt | wc -l

The count should be close to the number of genes with a GO term (``wc -l < go_genes.txt``). For the ColCEN files that come with EPICC, 28104 of the 31033 genes with a GO term are found. If the count is 0 or much lower, the IDs differ between the files: compare a few lines of each (``head go_genes.txt all_genes.txt``), for example for a prefix, a suffix such as a transcript number (``.1``), or a different naming system.

Step 4: add the files to the options file
+++++++++++++++++++++++++++++++++++++++++

Add both files to the genome's entry, and turn on the GO analysis:

.. code-block:: yaml

   GO: true
   genomes:
     MyGenome:
       genus: "Zea"
       species: "mays"
       gaf_file: "data/MyGenome_infoGO.tab"
       gene_info_file: "data/MyGenome_genes_info.tab"

Both files can be gzipped, and both can be given as URLs. In the builder, set them under the genome's entry on the "Reference Genomes" page ("Optional files"), and turn on "Gene Ontology analysis" in "Output Options". ``--go`` turns the analysis on for one run.

The database
++++++++++++

The database is an R package named ``org.<G><species>.eg.db``, where ``<G>`` is the first letter of the genus and ``<species>`` the species, for example ``org.Athaliana.eg.db`` for *Arabidopsis thaliana* or ``org.Zmays.eg.db`` for *Zea mays*. EPICC builds it into ``genomes/<GENOME>/GO/``, where ``<GENOME>`` is the genome name used in the sample file, so two genomes of the same species (e.g. ColCEN and TAIR10) each have their own. The NCBI taxonomy ID it needs is looked up from the genus and species, or taken from ``ncbi_taxid``. R takes only letters, digits and ``.`` in the name of a package, so ``genus`` and ``species`` can hold nothing else: for *Fragaria x ananassa*, write ``ananassa``. If the taxonomy ID of such a name is not the right one, set ``ncbi_taxid``.

EPICC builds the database itself, from the two files: a database built elsewhere (for example with AnnotationForge's ``makeOrgPackageFromNCBI``) cannot be used in its place.

To build the database before a run, for example to check the two files, name it as the target of a run:

.. code-block:: bash

   epicc run --samples my_samples.tsv -- genomes/ColCEN/GO/org.Athaliana.eg.db

If the files were added after a run, the GO analysis of a gene list can be run on its own with ``epicc output --plot-type go``; see :ref:`Performing GO analysis on target genes <ref-new-go-analysis>`.

.. _ref-help-structural-rna:

How to create your own Rfam library
===================================

.. note::

   You do not need this page for a standard run. EPICC finds the structural RNAs of each genome itself, with Infernal and Rfam, and depletes the classes in ``structural_rna_classes.filter`` (see :ref:`Small RNA processing <ref-srna-processing>`). Follow the steps below only to supply your own file through ``structural_rna_fafile`` in the genome block of the options file; it is then used as given.

How to get the file of structural RNAs from the Rfam database to filter from sRNA-seq in the EPICC pipeline.

Help: `Rfam sequence extraction <https://docs.rfam.org/en/latest/sequence-extraction.html>`__

- STEP 1: install easel::

    conda install easel

- STEP 2: download all Rfam fasta files from the database::

    wget ftp://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/Rfam.fa.gz .

- STEP 3: unzip and combine into one file::

    gunzip *.gz

- STEP 4: index the fasta file::

    esl-sfetch --index Rfam.fa

If the indexing does not work because of repetitive fasta sequences, try::

  awk 'BEGIN{RS=">"; FS="\n"; ORS=""} (FNR==1){next} { name=$1; seq=$0; gsub(/(^[^\n]*|)\n/,"",seq) } !(seen[name,seq]++){ print ">" $0 }' Rfam.fa

- STEP 5: create an ``.sql`` file (for example ``query_rRNA.sql``) that fetches the regions of interest which contains the following code::

    SELECT concat(fr.rfamseq_acc,'/',seq_start,'-',seq_end)
    FROM full_region fr, rfamseq rf, taxonomy tx, family f
    WHERE
    rf.ncbi_id = tx.ncbi_id
    AND f.rfam_acc = fr.rfam_acc
    AND fr.rfamseq_acc = rf.rfamseq_acc
    AND tx.ncbi_id = 4577 ## ncbi ID of the organism or interest, this is Zea mays
    AND f.type LIKE '%rRNA%' ## type of features to fetch
    AND is_significant = 1;

- STEP 6: repeat STEP 5 to create .sql files for all type of structural RNAs you want to filter, changing the ``f.type`` pattern (``%rRNA%`` in the example above).

- STEP 7: Get the corresponding accessions from mysql, replacing query.sql by the name of the previously created files::

    mysql -urfamro -hmysql-rfam-public.ebi.ac.uk -P4497 --skip-column-names --database Rfam < query.sql > accessions.txt

If using several files, run this command each time and concatenate the outputs, making sure each entry is unique, and all the accessions are present in the Rfam.fa::

  cat accessions_*.txt | sort -u > unique_accessions.txt
  while read accession
  do
          if [ $(grep $accession Rfam.fa | wc -l) -gt 0 ]; then
                  printf "$accession\n" >> good_accessions.txt
          fi
  done < unique_accessions.txt

- STEP 8: Extract the fasta sequences of the chosen accessions from the Rfam database, replacing the ``/path/to/Rfam.fa`` and ``/path/to/accessions.txt`` by the actual path to the file downloaded in STEP 2 and the ``good_accessions.txt`` file from STEP 7::

    esl-sfetch -f /path/to/Rfam.fa /path/to/accessions.txt > Rfam_ncRNAs.fa

- STEP 9: gzip the file::

    gzip Rfam_ncRNAs.fa

- STEP 10: Edit the ``structural_rna_fafile`` entry under the corresponding genome in the options file with this file (including the full path).
