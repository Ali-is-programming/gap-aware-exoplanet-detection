import pandas as pd
def studies():
    return pd.read_csv("literature.tsv",sep="|")
QUESTION="""On separate TESS sectors, at comparable control alert rates, does fitting a baseline per observing segment improve recovery when a gap overlaps a transit, compared with the same search using one baseline? Compare offset-prone SAP with corrected PDCSAP. The literature already treats visibility, weighting and nuisance trends. The test here concerns their behavior under a specific reproducible masking protocol. No priority claim is made."""
