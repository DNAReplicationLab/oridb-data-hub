table pombaseRnaGene
"Structural RNA genes from the PomBase GFF3"
    (
    string  chrom;              "Reference sequence"
    uint    chromStart;         "Start"
    uint    chromEnd;           "End"
    string  name;               "Systematic ID, e.g. SPATRNAALA.01"
    uint    score;              "Unused, always 0"
    char[1] strand;             "+ or -"
    uint    thickStart;         "Equal to chromStart: an RNA gene is not translated"
    uint    thickEnd;           "Equal to chromStart"
    uint    reserved;           "Colour, by RNA class"
    int     blockCount;         "Number of exons"
    int[blockCount] blockSizes; "Exon sizes"
    int[blockCount] chromStarts; "Exon starts relative to chromStart"
    string  geneName;           "Gene name, or empty"
    string  rnaClass;           "tRNA, rRNA, snoRNA, snRNA or sncRNA"
    )
