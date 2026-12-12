"""Calibrate on a small window. Recompute the large window or check its archive."""
import argparse
import json

from codec import compress, encode, learn, project, verify
from window import HERE, explore


def forecast(program):
    gate, scale, r, dj, db = program
    mask = ['eq', ['mod', 'n', ['mul', scale, 'q']], r]
    if gate:
        mask = ['and', ['jump', 'reference', 'n'], mask]
    return dict(mask=mask, jump_delta=dj, open_delta=db, closed_delta=0, generated_rank_delta=0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--quick', action='store_true')
    args = parser.parse_args()
    spec = json.loads((HERE / 'trial.json').read_text())
    meta = json.loads((HERE / 'model.json').read_text())
    path = HERE / 'genome.json'
    fields = [spec['reference']] + spec['fit_fields']
    small = explore(meta, spec['fit_height'], args.jobs, fields)
    base, *training = map(project, small['records'])
    errors, program = learn(base, training, small['height'])
    print('calibration', program, 'errors', errors, flush=True)
    if errors or forecast(program) != spec['forecast']:
        raise ValueError('calibration changed')
    fields.extend(spec['transfer_fields'])
    if args.quick:
        bundle = json.loads(path.read_text())
    else:
        raw = explore(meta, spec['height'], args.jobs, fields)
        bundle = compress(raw, spec, small)
        if bundle['info']['failed']:
            raise ValueError(('field transfer failed', bundle['info']['failed']))
    if (bundle['program'] != program or bundle['base']['height'] != spec['height']
            or bundle['fields'] != fields):
        raise ValueError('inconsistent archive')
    records = verify(bundle)
    print('round trip', len(records), 'fields', bundle['info']['digest'])
    if not args.quick:
        path.write_bytes(encode(bundle)+b'\n')


if __name__ == '__main__':
    main()
