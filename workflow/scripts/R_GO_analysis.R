#!/usr/bin/env Rscript

library(edgeR)
library(rrvgo)
library(topGO)
# after topGO, which attaches AnnotationDbi and its own select()
library(dplyr)
library(purrr)
library(stringr)

args = commandArgs(trailingOnly=TRUE)

script_dir<-dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)[1])))
source(file.path(script_dir, "gene_list.R"))

dbname<-args[1]
analysisname<-args[2]
refgenome<-args[3]
targetfile<-args[4]
backgroundfile<-args[5]
targetname<-args[6]
output_dir<-args[7]
genome_dir<-args[8]

godir <- normalizePath(file.path(genome_dir, refgenome, "GO"), mustWork=FALSE)
# Prepend the per-genome GO directory to .libPaths() so requireNamespace,
# library, and rrvgo's orgdb-driven calls below all resolve dbname against
# this genome's installed package -- not whichever same-named package
# happens to be in the conda env's R library from an earlier run with
# a different reference genome of the same species.
.libPaths(c(godir, .libPaths()))
if (!requireNamespace(dbname, quietly = TRUE)) {
	stop(paste0("GO database package '", dbname, "' not found in ", godir,
	            ". Run epicc with GO: true so the create_GO_database rule builds it first."))
}
library(dbname, character.only = TRUE)
# gene IDs are text, here and below: 007 is not 7, and NA is a name
info<-read.delim(file.path(godir, paste0(dbname,"_gaf_file.tab")), header=FALSE, quote="",
                 colClasses=c(V1="character"), na.strings=character(0))

fGO<-info[,c(1,6,10)]
colnames(fGO)<-c("GID","GO","EVIDENCE")
geneid2GO<-unique(fGO[,c(1,2)])
# every term of each gene: topGO looks a gene up by name, and in a vector
# with repeated names it would find the first term only
gene2GO<-split(as.character(geneid2GO$GO), as.character(geneid2GO$GID))

# Every GO output carries the analysis name and reference genome, like the
# other analysis-level RNA outputs (plot_expression__<analysis>__<genome>__...).
# Without them, two analyses sharing an output_dir and a target label (e.g. the
# same level name "WT" giving UP_in_WT) overwrite each other's tables (issue #101).
go_prefix<-function(name, ont) {
	paste0("topGO__",analysisname,"__",refgenome,"__",name,"__",ont)
}

# The files of an earlier run, which one that finds no term would leave as they are
clearGO<-function(name) {
	for ( ont in c("BP","MF") ) {
		unlink(paste0(output_dir, "/RNA/", c("GO/","GO/","plots/"), go_prefix(name, ont), c("_GOs.txt","_GIDs.txt","_treemap.pdf")), expand=FALSE)
	}
}

# genelist: a 0/1 factor over the background, 1 for the genes of the list
getGO<-function(genelist, target, ont, name) {
	listGenes<-names(genelist)[genelist == 1]
	GOdata<-new("topGOdata", 
				ontology = ont, 
				allGenes = genelist,
				annot = annFUN.gene2GO, 
				gene2GO = gene2GO)
	resultFisher<-runTest(GOdata, algorithm = "weight01", statistic = "fisher")
	nSigTerms<-sum(attributes(resultFisher)$score <= 0.01)
	# GenTable gives a row even when it is asked for none
	if (nSigTerms == 0) {
		print(paste0("No enriched ", ont, " term for ", name))
		return(invisible(NULL))
	}
	summary<-GenTable(GOdata, classicFisher = resultFisher, orderBy = "classicFisher", ranksOf = "classicFisher", topNodes = nSigTerms, numChar=1000)
	tab<-summary %>%
		rename_with(.cols = starts_with("apply"), .fn = ~ { if (length(.) > 0) { paste0("classicFisher") } else { . } }) %>%
		mutate(classicFisher = classicFisher %>% str_replace(pattern= "< *1e-30", replacement = "1e-30") %>% as.numeric())
	sigTerms<-tab$GO.ID
	genesInTerms<-genesInTerm(GOdata, sigTerms)
	genesInTerms2<-map(genesInTerms, ~ intersect(.x, listGenes) %>% paste(collapse = ","))
	tab2<-tab %>% 
		left_join(tibble(GO.ID = names(genesInTerms2), GID = genesInTerms2) %>% 
		tidyr::unnest(GID), by = "GO.ID")
	tab3<-tab %>%
		rename(GO=GO.ID) %>%
		merge(geneid2GO, by="GO") %>%
		merge(target, by="GID") %>%
		arrange(GO) %>%
		unique()
	write.table(tab2,paste0(output_dir,"/RNA/GO/",go_prefix(name, ont),"_GOs.txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	if (nrow(tab3) > 0) {
		write.table(tab3,paste0(output_dir,"/RNA/GO/",go_prefix(name, ont),"_GIDs.txt"),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE)
	}	
  
	scores<-setNames(-log10(as.numeric(tab$classicFisher)), tab$GO.ID)
  
	if (nrow(tab) > 1 ) {
		simMatrix<-calculateSimMatrix(tab$GO.ID,
									orgdb=dbname,
									ont=ont,
									method="Rel")
		if (! is.null(nrow(simMatrix))) {
			reducedTerms<-reduceSimMatrix(simMatrix,
										scores,
										threshold = 0.7,
										orgdb=dbname)
										
			pdf(paste0(output_dir,"/RNA/plots/",go_prefix(name, ont),"_treemap.pdf"), width=8, height=8)
			treemapPlot(reducedTerms, size = "score")
			dev.off()
		}
	}
}

# A gene list given by the user (epicc output --plot-type go), against the
# genes of the background: it stops, naming both files, when they can't be
# compared, and says how many of the list's genes the background lacks.
go_on_target_list<-function(allGenes) {
	target<-read_gene_list(targetfile)
	myInterestedGenes<-unique(target$GID)
	problem<-target_list_problem(myInterestedGenes, allGenes, targetfile, backgroundfile)
	if ( !is.null(problem) ) stop(problem, call. = FALSE)
	missing<-sum(!(myInterestedGenes %in% allGenes))
	if ( missing > 0 ) {
		message(missing, " of the ", length(myInterestedGenes), " genes of ", targetfile,
		        " are not in the background and are left out")
	}
	geneList<-factor(as.integer(allGenes %in% myInterestedGenes))
	names(geneList)<-allGenes
	for ( ont in c("BP","MF") ) {
		print(paste0("Getting ",ont," for ",targetname))
		getGO(geneList, target, ont, targetname)
	}
}

if (startsWith(backgroundfile, paste0(output_dir,"/RNA/DEG/counts__"))) {
	genecount<-read.delim(backgroundfile, header = TRUE, row.names = "GID", quote = "", check.names = FALSE,
	                      colClasses = c(GID = "character"), na.strings = character(0))
	target<-read_gene_list(targetfile)

	# every sample's, those without a unique DEG included (columns: <sample>__<replicate>)
	for ( samp in unique(sub("__.*", "", colnames(genecount))) ) {
		for ( deg in c("UP","DOWN") ) clearGO(paste0(deg,"_in_",samp))
	}

	genecount<-genecount[!grepl("^N_", rownames(genecount)), ]
	keep.exprs<-rowSums(cpm(genecount)>1)>=2
	filtered<-genecount[keep.exprs,]
	filtered$GID<-row.names(filtered)

	allGenes<-unique(unlist(filtered$GID))
	
	for ( samp in unique(target$Sample) ) {
		for ( deg in c("UP","DOWN") ) {
			samplename<-paste0(deg,"_in_",samp)
			sampletable<-filter(target, Sample==samp, DEG==deg)
			myInterestedGenes<-unique(unlist(sampletable$GID))
			geneList<-factor(as.integer(allGenes %in% myInterestedGenes))
			names(geneList)<-allGenes
			
			if (length(levels(geneList)) == 2) {			
				for ( ont in c("BP","MF") ) {
					print(paste0("Getting ",ont," for ",samplename))
					getGO(geneList, sampletable, ont, samplename)
				}
			} else {
				print("Target genes empty or not in the background list")
			}
		}
	}

} else if (startsWith(backgroundfile, paste0(output_dir,"/combined/bedfiles/"))) {

	clearGO(targetname)
	ref_genes<-read.delim(backgroundfile, header = FALSE, quote = "", col.names = c("Chr","Start","Stop","Name","Value","Strand"))
	# the GFF's ID attribute, not one ending in it (sequence_ID=, copy_num_ID=)
	ref_genes<-mutate(ref_genes, GID=str_replace(ref_genes$Name, pattern = "^(.*;)?ID=(gene:)?([^;]+).*", replacement = "\\3")) %>%
				select(-Name, -Value)
	allGenes<-unique(unlist(ref_genes$GID))
	
	go_on_target_list(allGenes)

	
} else {

	clearGO(targetname)
	background<-read_gene_list(backgroundfile)
	allGenes<-unique(unlist(background$GID))
	
	go_on_target_list(allGenes)
}
