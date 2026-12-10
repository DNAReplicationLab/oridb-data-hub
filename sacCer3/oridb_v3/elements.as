table oridbElements
"OriDB 3.0.0-trial.2.1 origin elements"
    (
    string  chrom;        "Reference sequence"
    uint    chromStart;   "Start, 0-based"
    uint    chromEnd;     "End, exclusive"
    string  name;         "OriDB element accession with its class appended, as in the BED export"
    uint    score;        "1000 for a confirmed element, 500 for a predicted one"
    char[1] strand;       "Strand the element matches on"
    uint    thickStart;   "Same as chromStart"
    uint    thickEnd;     "Same as chromEnd"
    uint    reserved;     "Colour, as itemRgb: blue A, brown B; dark confirmed, pale predicted"
    string  accession;    "OriDB element accession"
    string  elementClass; "A, B2 or B3"
    string  evidence;     "confirmed or predicted"
    string  origin;       "Accession of the origin this element belongs to"
    string  studyPmid;    "PubMed ID of the study that defined it"
    string  motifScore;   "Motif score as a percentage, or '.' where not scored"
    )
