table mcmChecSites
"Foss et al. 2024 MCM ChEC-seq binding sites, ranked by abundance (sacCer3)"
    (
    string  chrom;       "Reference sequence"
    uint    chromStart;  "Start, 0-based: the deposited site is one base"
    uint    chromEnd;    "End, exclusive"
    string  name;        "Foss2024_MCM_ and the rank, as OriDB names the call"
    uint    score;       "round(1000 x (n - rank + 1) / n): darker is higher ranked"
    char[1] strand;      "Not applicable"
    uint    thickStart;  "The site"
    uint    thickEnd;    "The site"
    uint    rank;        "Rank by MCM abundance, 1 is the most abundant"
    float   abundance;   "Deposited MCM abundance, one decimal"
    )
