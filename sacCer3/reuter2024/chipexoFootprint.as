table chipexoFootprint
"Reuter et al. 2024 ChIP-exo footprint, from the paper's tables as transcribed by OriDB"
    (
    string  chrom;           "Reference sequence"
    uint    chromStart;      "Start, 0-based"
    uint    chromEnd;        "End, exclusive"
    string  name;            "Call identifier, as OriDB names it"
    uint    score;           "Not used (0)"
    char[1] strand;          "Not applicable"
    string  dataset;         "Footprint class in the paper"
    string  protein;         "Protein footprinted"
    string  cellCyclePhase;  "Arrest in which it was mapped"
    )
