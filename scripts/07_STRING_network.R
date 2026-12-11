# 07 STRING network
source("scripts/paths.R")

run_figure7 <- function() {
  pkgs <- c("httr","igraph","ggplot2","patchwork","openxlsx","writexl")
  missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Install missing packages: ",paste(missing,collapse=", "))
  suppressPackageStartupMessages(library(ggplot2))
  root <- Sys.getenv("ASD_REVISION_DIR",
     unset=output_root)
  if(!dir.exists(root)) stop("Revision folder not found. Set ASD_REVISION_DIR first.")
  out <- file.path(root,"Revised Figure 7")
  cache <- file.path(out,"STRING_v12_0_raw")
  panel_dir <- file.path(out,"Individual panels")
  dir.create(cache,recursive=TRUE,showWarnings=FALSE)
  dir.create(panel_dir,recursive=TRUE,showWarnings=FALSE)
  base <- "https://version-12-0.string-db.org/api/tsv"
  taxon <- 9606L
  cutoff <- 400L
  pathway <- "functional"
  genes <- scan(what=character(),quiet=TRUE,text=paste(
    "G6PD PGD PGLS TKT TALDO1 TXN TXNRD1 TXNRD2 PRDX1 PRDX2 PRDX3 PRDX4 PRDX5 PRDX6",
    "GPX1 GPX2 GPX3 GPX4 SOD1 SOD2 SOD3 CAT GSR GSS GCLC GCLM HMOX1 NQO1 KEAP1",
    "NFE2L2 NOX1 NOX4 CYBB GLRX GLRX2 SRXN1"))
  stopifnot(length(genes)==36L,!anyDuplicated(genes))
  refresh <- identical(Sys.getenv("FIG7_REFRESH_STRING"),"1")
  read_tsv <- function(x, version=FALSE) read.delim(
    x,sep="\t",quote="",comment.char="",check.names=FALSE,stringsAsFactors=FALSE,
    colClasses=if(version) "character" else NA)
  requests <- list()
  fetch <- function(method, tag, params, required) {
    path <- file.path(cache,paste0(tag,".tsv"))
    keypath <- paste0(path,".request.txt")
    url <- paste(base,method,sep="/")
    request_text <- c(url,vapply(seq_along(params),function(i)
      paste0(names(params)[i],"=",gsub("\r","%0D",as.character(params[[i]]),fixed=TRUE)),
      character(1)))
    use_cache <- !refresh && file.exists(path) && file.exists(keypath) &&
      identical(readLines(keypath,warn=FALSE,encoding="UTF-8"),request_text)
    if(use_cache) {
      tab <- read_tsv(path,version=method=="version")
      if(!all(required %in% names(tab))) stop("Invalid cached TSV: ",path,
          ". Set FIG7_REFRESH_STRING=1 to retrieve it again.")
    } else {
      message("Retrieving STRING v12.0: ",method)
      ans <- tryCatch(httr::RETRY("GET",url,query=params,times=3,quiet=TRUE,
         httr::timeout(45),httr::user_agent("ASD-redox-panel-reproducibility/1.0")),
         error=function(e) stop("Could not reach the pinned STRING v12.0 server: ",
                                 conditionMessage(e),call.=FALSE))
      httr::stop_for_status(ans)
      if(!startsWith(ans$url,paste0("https://version-12-0.string-db.org/")))
        stop("The request redirected away from the pinned host: ",ans$url)
      bytes <- httr::content(ans,as="raw")
      tmp <- tempfile(tmpdir=cache)
      on.exit(unlink(tmp),add=TRUE)
      writeBin(bytes,tmp)
      tab <- tryCatch(read_tsv(tmp,version=method=="version"),error=function(e) stop("Invalid TSV from ",url))
      if(!all(required %in% names(tab))) stop("Unexpected columns from ",url,
           ". No cache was updated.")
      if(!file.copy(tmp,path,overwrite=TRUE)) stop("Cannot save ",path)
      writeLines(request_text,keypath,useBytes=TRUE)
      Sys.sleep(1)
    }
    requests[[tag]] <<- data.frame(endpoint=url,file=basename(path),
                md5=unname(tools::md5sum(path)),read_from_cache=use_cache,
                source_file_mtime_utc=format(file.info(path)$mtime,tz="UTC",usetz=TRUE))
    tab
  }
  # The legacy version endpoint is informational: its schema can differ
  # from current documentation. The data requests below require the pinned
  # host and validate the mapping/network tables independently.
  version_url <- paste(base,"version",sep="/")
  version_body <- file.path(cache,"Version_raw.txt")
  version_status <- "Not checked"
  if(refresh || !file.exists(version_body)) {
    version_response <- tryCatch(httr::GET(version_url,httr::timeout(15)),
                                  error=function(e) e)
    if(inherits(version_response,"response") &&
       httr::status_code(version_response)==200L &&
       startsWith(version_response$url,"https://version-12-0.string-db.org/")) {
      writeBin(httr::content(version_response,as="raw"),version_body)
      version_status <- "Archived version response saved; see Version_raw"
    } else version_status <- "Legacy metadata unavailable; pinned data host still required"
    Sys.sleep(1)
  } else version_status <- "Using cached legacy version response; see Version_raw"
  if(file.exists(version_body)) {
    version_lines <- tryCatch(readLines(version_body,warn=FALSE,encoding="UTF-8"),
                              error=function(e) character())
    # Bound the workbook copy. The original response remains in the raw folder.
    version_lines <- substr(head(version_lines,15),1,500)
    if(!length(version_lines)) version_lines <- "(Empty response)"
    requests[["Version"]] <- data.frame(endpoint=version_url,file=basename(version_body),
        md5=unname(tools::md5sum(version_body)),read_from_cache=startsWith(version_status,"Using"),
        source_file_mtime_utc=format(file.info(version_body)$mtime,tz="UTC",usetz=TRUE))
  } else version_lines <- "(No response archived)"
  caller <- "asd-redox-panel-reproducibility"
  candidates <- fetch("get_string_ids","Mapping",
      list(identifiers=paste(genes,collapse="\r"),species=taxon,echo_query=1L,caller_identity=caller),
      c("queryIndex","stringId","ncbiTaxonId","preferredName"))
  if(anyNA(candidates$queryIndex) || any(!candidates$queryIndex %in% (seq_along(genes)-1L)) ||
     anyNA(candidates$ncbiTaxonId) || any(candidates$ncbiTaxonId!=taxon) ||
     anyNA(candidates$stringId) || any(!startsWith(candidates$stringId,"9606.")))
    stop("Mapping response contains an unexpected index, taxon or STRING identifier.")
  candidates$input_symbol <- genes[candidates$queryIndex+1L]
  if("queryItem" %in% names(candidates) &&
     !all(toupper(candidates$queryItem)==candidates$input_symbol))
     stop("Mapping query items do not match the submitted gene order.")

  mapping <- do.call(rbind,lapply(genes,function(g) {
    x <- candidates[candidates$input_symbol==g,,drop=FALSE]
    ids <- unique(x$stringId)
    exact <- unique(x$stringId[!is.na(x$preferredName) & toupper(x$preferredName)==g])
    picked <- if(length(exact)==1L) exact else if(length(ids)==1L) ids else NA_character_
    status <- if(!length(ids)) "Unmapped" else if(is.na(picked)) "Ambiguous" else
      if(length(exact)==1L) "Mapped: exact symbol" else "Mapped: STRING best match; non-exact"
    data.frame(input_symbol=g,string_id=picked,
      preferred_name=if(is.na(picked)) NA_character_ else x$preferredName[match(picked,x$stringId)],
      API_returned_ids=length(ids),mapping_status=status)
  }))
  mult <- !is.na(mapping$string_id) & (duplicated(mapping$string_id) |
              duplicated(mapping$string_id,fromLast=TRUE))
  if(any(mult)) {
    mapping$mapping_status[mult] <- "Excluded: multiple input symbols share this STRING ID"
    mapping$string_id[mult] <- NA_character_
  }
  vertices <- mapping[!is.na(mapping$string_id),c("string_id","input_symbol","preferred_name")]
  stopifnot(nrow(vertices)>1L,!anyDuplicated(vertices$string_id))
  channels <- c("nscore","fscore","pscore","ascore","escore","dscore","tscore")
  edge_fields <- c("stringId_A","stringId_B","preferredName_A","preferredName_B",
                   "ncbiTaxonId","score",channels)
  edges <- fetch("network","Network",
      list(identifiers=paste(vertices$string_id,collapse="\r"),species=taxon,
           network_type=pathway,required_score=cutoff,add_nodes=0L,caller_identity=caller),
      edge_fields)
  edges <- edges[,edge_fields]
  if(nrow(edges)<1L) stop("No interactions returned; check the pinned export.")
  if(anyNA(edges$ncbiTaxonId) || any(edges$ncbiTaxonId!=taxon) ||
     !all(c(edges$stringId_A,edges$stringId_B) %in% vertices$string_id) ||
     any(edges$stringId_A==edges$stringId_B))
    stop("Unexpected taxon, added node or self-edge; check the raw export.")
  if(any(!is.finite(edges$score)) || any(edges$score<cutoff/1000) || any(edges$score>1))
    stop("Combined scores do not match the requested threshold or 0–1 scale.")
  ekey <- function(a,b) paste(pmin(a,b),pmax(a,b),sep=" / ")
  k <- ekey(edges$stringId_A,edges$stringId_B)
  if(anyDuplicated(k)) {
    dup <- unique(k[duplicated(k)])
    for(key in dup) if(nrow(unique(edges[k==key,c("score",channels),drop=FALSE]))!=1L)
      stop("Inconsistent channel scores for duplicate undirected edge: ",key)
    edges <- edges[!duplicated(k),,drop=FALSE]
  }
  for(nm in channels) if(any(!is.na(edges[[nm]]) &
      (!is.finite(edges[[nm]]) | edges[[nm]]<0 | edges[[nm]]>1)))
    stop("Unexpected score scale for channel ",nm)
  lookup <- setNames(vertices$input_symbol,vertices$string_id)
  edges$input_A <- unname(lookup[edges$stringId_A])
  edges$input_B <- unname(lookup[edges$stringId_B])
  g <- igraph::graph_from_data_frame(edges[,c("stringId_A","stringId_B","score")],
         directed=FALSE,vertices=vertices)
  deg <- igraph::degree(g)
  bet <- igraph::betweenness(g,directed=FALSE,weights=NA,normalized=FALSE)
  close <- igraph::closeness(g,mode="all",weights=NA,normalized=TRUE)
  close[!is.finite(close) | deg==0L] <- NA_real_
  central <- data.frame(input_symbol=vertices$input_symbol,string_id=vertices$string_id,
      preferred_name=vertices$preferred_name,degree=unname(deg[vertices$string_id]),
      betweenness=unname(bet[vertices$string_id]),
      closeness_reachable=unname(close[vertices$string_id]))
  stopifnot(sum(central$degree)==2L*nrow(edges))
  central <- central[order(-central$degree,central$input_symbol),,drop=FALSE]
  central$degree_rank <- as.integer(rank(-central$degree,ties.method="min"))
  mapping$degree <- central$degree[match(mapping$string_id,central$string_id)]
  mapping$network_status <- ifelse(is.na(mapping$degree),"Not in mapped graph",
      ifelse(mapping$degree==0L,"Mapped isolate","Mapped with retained links"))

  historical <- data.frame(gene_A="HMOX1",
      gene_B=c("TXNRD2","PRDX2","PRDX6","PRDX3","G6PD","SOD3"),
      archived_score=c(.404,.411,.423,.472,.527,.550))
  historical$pinned_score <- edges$score[match(ekey(historical$gene_A,historical$gene_B),
                                              ekey(edges$input_A,edges$input_B))]
  historical$matches_to_three_decimals <- !is.na(historical$pinned_score) &
    abs(historical$pinned_score-historical$archived_score)<0.0005
  benchmarks <- data.frame(input_symbols=length(genes),mapped=nrow(vertices),
      mapped_isolates=sum(central$degree==0L),unique_edges=nrow(edges),
      GPX1_mapping=mapping$mapping_status[mapping$input_symbol=="GPX1"],
      GPX1_network=mapping$network_status[mapping$input_symbol=="GPX1"],
      GPX1_degree=mapping$degree[mapping$input_symbol=="GPX1"],
      archived_scores_matching=sum(historical$matches_to_three_decimals),
      archived_scores_checked=nrow(historical))

  # The verified submission export has 35 mapped proteins and 409 edges.
  # Do not overwrite the figure if a future query returns a changed graph.
  if(nrow(vertices)!=35L || nrow(edges)!=409L ||
     sum(historical$matches_to_three_decimals)!=6L ||
     !is.na(mapping$string_id[mapping$input_symbol=="GPX1"]) ||
     any(mapping$mapping_status[!is.na(mapping$string_id)]!="Mapped: exact symbol"))
    stop("STRING output differs from the verified submission export; inspect the raw responses before updating Figure 7.")

  # A perimeter layout keeps labels apart in a dense network.
  # Mapped isolates are plotted like all other vertices but have no link.
  nodes <- central[order(central$input_symbol),,drop=FALSE]
  theta <- pi/2-2*pi*(seq_len(nrow(nodes))-1L)/nrow(nodes)
  nodes$x <- cos(theta)
  nodes$y <- sin(theta)
  radius <- rep(1.10,nrow(nodes))
  radius[nodes$input_symbol %in% c("CAT","PGD")] <- 1.22
  radius[nodes$input_symbol %in% c("TXNRD2","CYBB","NQO1")] <- 1.09
  nodes$lx <- radius*nodes$x
  nodes$ly <- radius*nodes$y
  dx <- c(TXNRD2=-.065,CYBB=.04,PGD=-.035,NQO1=.035,PRDX1=-.055)
  isolate_label <- nodes$input_symbol %in% names(dx)
  nodes$lx[isolate_label] <- nodes$lx[isolate_label] + unname(dx[nodes$input_symbol[isolate_label]])
  nodes$hjust <- ifelse(nodes$x>0.2,0,ifelse(nodes$x< -0.2,1,.5))
  ed <- edges
  ix <- match(ed$stringId_A,nodes$string_id)
  iy <- match(ed$stringId_B,nodes$string_id)
  ed$x <- nodes$x[ix]; ed$y <- nodes$y[ix]
  ed$xend <- nodes$x[iy]; ed$yend <- nodes$y[iy]
  pal <- "#365E73"
  common <- theme_minimal(base_size=11) + theme(
    plot.title=element_text(face="bold",size=13),
    plot.subtitle=element_text(size=9),
    plot.margin=margin(7,12,7,12),
    legend.title=element_text(size=9),
    legend.text=element_text(size=8))
  A <- ggplot() +
    geom_segment(data=ed,aes(x,y,xend=xend,yend=yend,linewidth=score),
                 colour="#728CA0",alpha=.16,lineend="round") +
    geom_point(data=nodes,aes(x,y,size=degree),shape=21,fill=pal,
               colour="white",stroke=.3) +
    geom_text(data=nodes,aes(lx,ly,label=input_symbol,hjust=hjust),
              size=3.1,colour="#171717") +
    scale_size_continuous(range=c(2.3,5.0),breaks=c(10,20,30),name="Number of connections") +
    scale_linewidth_continuous(range=c(.18,.63),limits=c(.4,1),breaks=c(.4,.6,.8,1),
                               name="STRING combined confidence score",
                               guide=guide_legend(override.aes=list(alpha=.8))) +
    coord_equal(xlim=c(-1.48,1.48),ylim=c(-1.34,1.34),clip="off") +
    labs(title="STRING functional associations among curated redox proteins",
         subtitle=sprintf("Human STRING v12.0 | %d of %d input genes mapped | %d associations",
                          nrow(vertices),length(genes),nrow(edges)),
         x=NULL,y=NULL) +
    common + theme(legend.position="bottom",panel.grid=element_blank(),
         axis.title=element_blank(),axis.text=element_blank(),
         axis.ticks=element_blank(),axis.line=element_blank())
  # Keep all ties at the tenth-ranked position.
  top <- central[central$degree_rank<=10L & central$degree>0L,,drop=FALSE]
  top$display <- factor(top$input_symbol,levels=rev(top$input_symbol))
  B <- ggplot(top,aes(y=display,x=degree)) +
    geom_col(width=.62,fill=pal) +
    geom_text(aes(label=degree),hjust=-.22,size=3.1,colour="#171717") +
    scale_x_continuous(expand=expansion(mult=c(0,.15))) +
    labs(title="Highest-degree proteins in the curated STRING network",
         x="Number of connections within the network",y=NULL) +
    common + theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank())
  combined <- patchwork::wrap_plots(list(A,B),ncol=1,heights=c(1.6,1)) +
    patchwork::plot_annotation(tag_levels="A")
  save_plot <- function(p,stem,w,h) {
    pdf_device <- if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggsave(paste0(stem,".pdf"),p,device=pdf_device,width=w,height=h,bg="white")
    ggsave(paste0(stem,".png"),p,width=w,height=h,dpi=600,bg="white")
    ggsave(paste0(stem,".tiff"),p,width=w,height=h,dpi=600,bg="white",compression="lzw")
  }

  notes <- c(
    "Human STRING v12.0, functional mode; combined confidence at least 0.400, zero added interactors and no evidence-channel filtering.",
    "Functional associations are not necessarily direct physical binding. All seven STRING channel scores are retained, including the STRING coexpression channel; these do not come from Figures 1–6.",
    "Degree is the number of distinct neighbors in this undirected graph. Betweenness is unweighted and unnormalized. Closeness is unweighted, normalized over reachable proteins, and undefined for mapped isolates.",
    "Mapping decisions are recorded for all 36 requested symbols. STRING returns best matches; the returned ID count is not a count of all possible aliases. The graph includes accepted mappings, including degree-zero isolates. GPX1 had no match in the submitted pinned symbol query and is not treated as a mapped isolate.",
    "Panel B shows up to ten highest-ranked proteins by degree, including ties at the boundary; the full ranking is in Centrality.",
    "The six archived scores are spot checks, not a test of identity with the complete archived graph. The figure is based on the current pinned export regardless of match count.",
    "The network provides biological context for the curated redox panel. It does not validate ASD-associated differential correlations or identify ASD-specific hubs. No statistical overlap test was performed.",
    "Source: STRING functional protein association networks, v12.0 (https://version-12-0.string-db.org/); figure redrawn from its API scores.")
  tabs <- list(Summary=benchmarks,
               Settings=data.frame(version_pinned="12.0",version_endpoint_status=version_status,species="Homo sapiens",
                 taxon_id=taxon,network_type=pathway,required_score_0_1000=cutoff,
                 add_nodes=0L,channel_filter="None",base_endpoint=base),
               Mapping=mapping,Mapping_API_results=candidates,
               Scored_edges=edges,Centrality=central,Historical_score_check=historical,
               Evidence_fields=data.frame(field=c("score",channels),
                 description=c("Combined confidence","Genomic neighborhood","Gene fusion",
                               "Phylogenetic co-occurrence","Co-expression in STRING",
                               "Experiments","Curated databases","Text mining")),
               Requests=do.call(rbind,requests), Version_raw=data.frame(line=version_lines),
               Notes=data.frame(note=notes),Session=data.frame(line=capture.output(sessionInfo())))
  # Write a data-only OOXML workbook without drawing relationships.
  s12 <- file.path(out,"Supplementary_Table_S12_STRING_Redox_Context.xlsx")
  tmp_book <- tempfile("S12_",tmpdir=out,fileext=".xlsx")
  on.exit(unlink(tmp_book),add=TRUE)
  writexl::write_xlsx(tabs,tmp_book)
  stopifnot(identical(openxlsx::getSheetNames(tmp_book),names(tabs)),
            nrow(openxlsx::read.xlsx(tmp_book,sheet="Mapping"))==36L,
            nrow(openxlsx::read.xlsx(tmp_book,sheet="Scored_edges"))==409L,
            nrow(openxlsx::read.xlsx(tmp_book,sheet="Centrality"))==35L)
  if(!file.copy(tmp_book,s12,overwrite=TRUE)) stop("Cannot write S12. Close the workbook in Excel and retry.")
  save_plot(combined,file.path(out,"Figure7_A-B"),9,10.5)
  save_plot(A,file.path(panel_dir,"A_STRING_functional_associations"),7.5,6.4)
  save_plot(B,file.path(panel_dir,"B_Highest_degree_proteins"),7.5,4.6)
  writeLines(notes,file.path(out,"Figure7_Analysis_Notes.txt"))
  print(benchmarks,row.names=FALSE)
  print(historical,row.names=FALSE)
  print(top[,c("input_symbol","degree","degree_rank")],row.names=FALSE)
  message("Figure 7 and Table S12 saved to: ",normalizePath(out))
}
run_figure7()
