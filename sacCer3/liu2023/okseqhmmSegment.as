table okseqhmmSegment
"OKseqHMM segment of the Hennion 2020 RFD profile (Liu et al. 2023); a segment, not an origin position"
    (
    string  chrom;          "Reference sequence"
    uint    chromStart;     "Segment start, 0-based (published 1-based start minus 1)"
    uint    chromEnd;       "Segment end, exclusive (published 1-based inclusive end, clipped to the chromosome)"
    string  name;           "Identifier given here, numbered in published file order; not an OriDB accession"
    uint    score;          "Not used: the published files carry no score"
    char[1] strand;         "Not applicable"
    string  hmm_state;      "HMM state: Up = initiation zone, Down = termination zone, Flat_high or Flat_low = constant RFD"
    uint    published_start; "Start as published, 1-based"
    uint    published_end;  "End as published, 1-based inclusive"
    uint    clipped_bp;     "Base pairs removed because the published interval ran past the chromosome end"
    )
