"""Download the open data used by step 19h into data/external_bdg2 (about 190 MB).

  Building Data Genome 2 (Miller et al., Sci. Data 7 (2020) 368, https://doi.org/10.1038/s41597-020-00712-x):
      metadata.csv, electricity_cleaned.csv, weather.csv from github.com/buds-lab/building-data-genome-project-2
  NASA POWER hourly API (https://power.larc.nasa.gov): ALLSKY_SFC_SW_DWN, CLRSKY_SFC_SW_DWN, T2M, UTC, 2016-2017, at the
      coordinates of the four BDG2 sites used.
The SHA-256 checksums of the files used for the article are listed in REPRODUCTION.md. NASA POWER may revise its data
between releases, so a new download can differ slightly from the files used for the article."""
import os, urllib.request
OUT = os.path.join('data', 'external_bdg2'); os.makedirs(os.path.join(OUT, 'nasa_power'), exist_ok=True)
UA = {'User-Agent': 'solar-heat-reproduction/1.0'}
BDG2 = 'https://media.githubusercontent.com/media/buds-lab/building-data-genome-project-2/master/data/'
FILES = {'metadata.csv': 'metadata/metadata.csv', 'electricity_cleaned.csv': 'meters/cleaned/electricity_cleaned.csv', 'weather.csv': 'weather/weather.csv'}
SITES = {'Rat': ('38.9035', '-77.0053'), 'Hog': ('44.9788', '-93.2554'), 'Mouse': ('51.5219', '-0.1201'), 'Fox': ('33.4244', '-111.9281')}
def get(url, path):
    if os.path.exists(path): print('exists', path); return
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=600) as r, open(path, 'wb') as f: f.write(r.read())
    print('downloaded', path, os.path.getsize(path))
for name, rel in FILES.items(): get(BDG2 + rel, os.path.join(OUT, name))
for s, (lat, lon) in SITES.items():
    get('https://power.larc.nasa.gov/api/temporal/hourly/point?parameters=ALLSKY_SFC_SW_DWN,CLRSKY_SFC_SW_DWN,T2M&community=RE'
        f'&longitude={lon}&latitude={lat}&start=20160101&end=20171231&format=CSV&time-standard=UTC', os.path.join(OUT, 'nasa_power', s + '.csv'))
