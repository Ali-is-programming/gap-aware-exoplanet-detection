# Gap-aware exoplanet detection

Streamlit Community Cloud edition. Use Python 3.12 and run `streamlit run app.py` from this directory after installing requirements.txt.

**Start here** runs a guided box search on a real WASP-18 observation. The second example is a planet candidate from the TESS Objects of Interest catalog, TIC 233823679. Compare its three sectors. Neither search establishes a new discovery.

**Observation explorer** searches MAST by numeric TIC using Astroquery. External lookups depend on archive availability. The app includes ten WASP-18 sectors, three TOI-4478 sectors and the calibration example. Each NPZ contains the six original light-curve columns used by the app, checked against the MAST product. The JSON records give the source link and separate original FITS and extracted data checksums.

**Phase 14** displays saved searches with exact event plot excerpts for all 50 stars. Phase 13 and the original study use frozen results. Public trial tables include selected numeric measurements and classification columns. A missing fit is marked separately. The desktop archive includes the full research files.

**Scientific reports** generates a PDF and ZIP for download. Downloads and generated work are session-specific and temporary. The public app allows ten extra observations up to 24 MiB each and six trial pairs per interactive experiment. No credentials are needed by viewers.
