library(Gviz)
library(ggplotify)
library(TxDb.Mmusculus.UCSC.mm9.knownGene)

txdb <- TxDb.Mmusculus.UCSC.mm9.knownGene
# 假设 id3_smad_peaks 是提取出的 GRanges 对象
options(ucscChromosomeNames = FALSE)

axTrack <- GenomeAxisTrack()
geneTrack <- GeneRegionTrack(txdb, genome = "mm9", chromosome = "chr4", 
                             start = 135650000, end = 135710000, 
                             name = "Id3", fill = "#2E8B57")
track_mESC <- AnnotationTrack(id3_smad_peaks, name = "SMAD1/5 (mESC)", 
                              genome = "mm9", chromosome = "chr4", 
                              shape = "box", fill = "#E31A1C")

# 绘制 Gviz 图
plotTracks(list(axTrack, geneTrack, track_mESC), from = 135650000, to = 135710000)