table pombaseGene
"Protein-coding genes from the PomBase GFF3"
    (
    string  chrom;              "Reference sequence"
    uint    chromStart;         "Start of the gene model"
    uint    chromEnd;           "End of the gene model"
    string  name;               "Systematic ID, e.g. SPAC1002.01"
    uint    score;              "Unused, always 0"
    char[1] strand;             "+ or -"
    uint    thickStart;         "Start of coding region"
    uint    thickEnd;           "End of coding region"
    uint    reserved;           "Colour, by characterisation status"
    int     blockCount;         "Number of exons"
    int[blockCount] blockSizes; "Exon sizes"
    int[blockCount] chromStarts; "Exon starts relative to chromStart"
    string  geneName;           "Gene name, e.g. cdc18, or empty"
    string  status;             "PomBase characterisation status"
    string  uniprot;            "UniProt accession, or empty"
    )
