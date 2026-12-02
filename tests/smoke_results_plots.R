# Exercise actual R devices and 0, 1, and multiple-association inputs.
setClass("SmokeSnakemake", slots=c(input="list", params="list", output="list"))
root <- tempfile("results-r-")
dir.create(root)
on.exit(unlink(root, recursive=TRUE))
fixture <- data.frame(SOURCE=c("SV","SV","SV","GENOMISER_SMALL"),
                      SV_ID=c("del","del","inv","small"),
                      GENE=c("A","A","B","A"),
                      RANK_GROUP=c("CLASSIFIED_CNV","CLASSIFIED_CNV","UNCLASSIFIED_OR_NON_CNV","."),
                      SV_RANK=c("1","1","1","."),
                      SV_GENE_RELATIONSHIP=c("PARTIAL_GENE_OVERLAP","PARTIAL_GENE_OVERLAP","INVERSION_SPANS_INTACT_GENE","."),
                      POPULATION_AF=c("0","0",".","."),
                      EXOMISER_HPO_SCORE=c("0","0",".","."),
                      EXOMISER_HPO_STATUS=c("EVALUATED","EVALUATED","NOT_EVALUATED_OR_INVALID","."),
                      QUALITY_CHECK=c(".",".","REVIEW","."),
                      GENOMISER_MOI=c("AD","AR",".","AD"))
for (n in c(0,1,4)) {
  path <- file.path(root,paste0(n,".tsv.gz"))
  handle <- gzfile(path,"wt")
  write.table(head(fixture,n),handle,sep="\t",quote=FALSE,row.names=FALSE)
  close(handle)
  for (mode in c("population","phenotype","checks")) {
    prefix <- file.path(root,paste(n,mode,sep="_"))
    outputs <- as.list(setNames(paste0(prefix,c(".pdf",".png",".svg")),c("pdf","png","svg")))
    env <- new.env()
    env$snakemake <- new("SmokeSnakemake",input=list(results=path),
                         params=list(mode=mode,top_n=10),output=outputs)
    sys.source("r_plots/plot_results.R", envir=env)
    stopifnot(all(file.info(unlist(outputs))$size>0))
  }
}
unlink(root,recursive=TRUE)
