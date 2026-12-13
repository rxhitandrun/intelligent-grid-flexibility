"""Experiment 010 data gate: RAPT House E + ERA5-Land.
Reads an author-provided HDF or a faithful CSV export. No gap filling.
Use a winter date (not a DST transition) with complete observations.
Published preprocessed RAPT data may already contain short interpolations.
"""

from pathlib import Path
import argparse, hashlib, json, urllib.parse, urllib.request
from datetime import datetime, timezone
import numpy as np
import pandas as pd

DOI = 'https://doi.org/10.5281/zenodo.3581895'
COLS = ['E_total_cons_power', 'E_prod_power']
TZ = 'Europe/Zurich'
LAT, LON = 47.05, 8.31  # regional representative coordinate, not private household address


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_house(path):
    if path.suffix.lower() in ('.hdf', '.h5', '.hdf5'):
        try:
            d = pd.read_hdf(path)
        except ImportError as exc:
            raise RuntimeError(
                'HDF reader needs PyTables. Use a separate compatible Python environment to export a faithful CSV if necessary; do not alter working research environment.'
            ) from exc
    else:
        d = pd.read_csv(path, index_col=0)
    require(set(COLS) <= set(d.columns), f'Missing House E columns; found {list(d.columns)}')
    d = d[COLS].apply(pd.to_numeric, errors='raise')
    d.index = pd.to_datetime(d.index, errors='raise')
    if d.index.tz is not None:
        d.index = d.index.tz_convert(TZ)
    else:
        # Dataset documentation: Swiss local timestamps. Do not guess ambiguous DST hours.
        # Select one local day before localisation (below).
        pass
    return d.sort_index()


def aggregate_day(d, day):
    start = pd.Timestamp(day)
    end = start + pd.Timedelta(days=1)
    require(start == start.normalize() and start.tz is None, 'Supply calendar date YYYY-MM-DD')
    begin = start.tz_localize(TZ)
    finish = end.tz_localize(TZ)
    require(finish - begin == pd.Timedelta(hours=24), 'DST transition day not supported')
    if d.index.tz is None:
        v = d.loc[(d.index >= start) & (d.index < end)].copy()
        v.index = v.index.tz_localize(TZ, ambiguous='raise', nonexistent='raise')
    else:
        v = d.loc[(d.index >= begin) & (d.index < finish)].copy()
    target = pd.date_range(begin, finish, freq='5min', inclusive='left')
    require(
        v.index.equals(target),
        f'{day}: expected 288 consecutive 5-minute records without duplicates; found {len(v)}',
    )
    a = v.to_numpy(dtype=float)
    require(
        np.isfinite(a).all(),
        'Missing/nonfinite source values; choose another day. No interpolation performed.',
    )
    require(
        (a >= 0).all(),
        'Negative power in source; inspect original sign convention, no clipping performed',
    )
    q = v.resample('15min', label='left', closed='left').mean() / 1000.0
    q.columns = ['load_kw', 'pv_kw']
    require(
        len(q) == 96 and q.load_kw.sum() > 0 and q.pv_kw.sum() > 0,
        'Zero generation/demand or wrong interval count',
    )
    require(
        np.allclose(v.sum().to_numpy() / 1000 / 12, q.sum().to_numpy() / 4, rtol=0, atol=1e-9),
        'Energy aggregation failure',
    )
    return q


def weather(q, cache):
    utc = q.index.tz_convert('UTC')
    h = utc.floor('h').unique()
    params = dict(
        latitude=LAT,
        longitude=LON,
        start_date=str(h[0].date()),
        end_date=str(h[-1].date()),
        hourly='temperature_2m',
        models='era5_land',
        temperature_unit='celsius',
        timezone='GMT',
    )
    url = 'https://archive-api.open-meteo.com/v1/archive?' + urllib.parse.urlencode(params)
    if cache.exists():
        payload = json.loads(cache.read_text())
        require(payload.get('request_url') == url, 'Cached weather request mismatch')
        raw = payload['response']
    else:
        try:
            with urllib.request.urlopen(url, timeout=45) as f:
                raw = json.load(f)
        except Exception as exc:
            raise RuntimeError(
                'ERA5-Land request failed. Electrical data have not been fabricated; retry later or use a valid cached response.'
            ) from exc
        require('hourly' in raw and not raw.get('error'), 'Invalid weather response')
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(dict(request_url=url, response=raw), indent=2))
    require(
        raw['hourly_units']['temperature_2m'] == '°C' and raw['utc_offset_seconds'] == 0,
        'Unexpected weather units or timezone',
    )
    t = pd.Series(
        raw['hourly']['temperature_2m'],
        index=pd.to_datetime(raw['hourly']['time'], utc=True),
        dtype=float,
    )
    require(t.index.is_unique, 'Duplicate weather timestamps')
    selected = t.reindex(utc.floor('h')).to_numpy()
    require(np.isfinite(selected).all(), 'Weather gaps; no interpolation/fallback')
    return selected, url


def main():
    ap = argparse.ArgumentParser(__doc__)
    ap.add_argument('--file', required=True, type=Path)
    ap.add_argument('--day', required=True)
    ap.add_argument('--out', type=Path, default=Path('data/processed/rapt_house_e.csv'))
    args = ap.parse_args()
    d = read_house(args.file)
    print('RAPT source time range:', d.index.min(), d.index.max(), 'rows:', len(d), flush=True)
    q = aggregate_day(d, args.day)
    print(
        'Electrical data gate passed. 288 source samples -> 96 quarter-hour means; load kWh:',
        q.load_kw.sum() / 4,
        'PV kWh:',
        q.pv_kw.sum() / 4,
        flush=True,
    )
    cache = args.out.with_suffix('.weather.json')
    t, url = weather(q, cache)
    q['temperature_c'] = t
    q.insert(0, 'timestamp_utc', q.index.tz_convert('UTC').strftime('%Y-%m-%dT%H:%M:%SZ'))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    q.to_csv(args.out, index=False)
    meta = dict(
        dataset='iHomeLab RAPT House E',
        doi=DOI,
        paper='https://doi.org/10.3390/data5010017',
        license='CC-BY (author paper)',
        original_filename=args.file.name,
        source_sha256=sha(args.file),
        source_columns=COLS,
        source_units='W',
        source_resolution_minutes=5,
        source_time_zone=TZ,
        day=args.day,
        output_sha256=sha(args.out),
        output_resolution_minutes=15,
        output_power_units='kW (mean)',
        load_kwh=float(q.load_kw.sum() / 4),
        pv_kwh=float(q.pv_kw.sum() / 4),
        weather_source='ERA5-Land via Open-Meteo, CC BY 4.0; regional reanalysis, not on-site measurements',
        weather_url=url,
        weather_cache_sha256=sha(cache),
        weather_coordinates=[LAT, LON],
        weather_temperature_units='C',
        weather_mapping='Hourly temperature held constant over four quarters',
        caveats='Author-preprocessed data: may include interpolation up to 15 minutes. No additional gap filling. House E measured demand is retained as-is; modelled EV/heat pump loads represent incremental electrification, not replacement of observed appliances. Regional transfer to German benchmark is not site validation.',
        created_utc=datetime.now(timezone.utc).isoformat(),
    )
    args.out.with_suffix('.json').write_text(json.dumps(meta, indent=2))
    print('Weather gate passed; output:', args.out, 'provenance:', args.out.with_suffix('.json'))


if __name__ == '__main__':
    main()
