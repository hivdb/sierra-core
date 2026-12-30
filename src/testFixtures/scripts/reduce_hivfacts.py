#!/usr/bin/env python3
"""Creates src/testFixtures/resources/testvirus from the data of hivfacts.

Usage: reduce_hivfacts.py HIVFACTS_DIR

Many expected values of the tests depend on these files. Run this only when a
test needs data which is missing, not after every update of hivfacts.
"""
import json
import os
import shutil
import sys

SOURCE = os.path.join(sys.argv[1], 'data')
TARGET = os.path.join(os.path.dirname(__file__), '..', 'resources', 'testvirus')
SUBTYPES = ['A', 'B']
ALGORITHMS = {'HIVDB': ['9.2', '9.8', '10.2'], 'ANRS': ['34'], 'Rega': ['10.0']}


def read(path):
    with open(os.path.join(SOURCE, path)) as f:
        return json.load(f)


def write(folder, path, data):
    path = os.path.join(TARGET, folder, path)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        if isinstance(data, list) and len(data) > 100:
            # one item per line
            f.write('[\n' + ',\n'.join(json.dumps(x, separators=(',', ':')) for x in data) + '\n]\n')
        else:
            json.dump(data, f, indent=2)
            f.write('\n')


def common(folder, suffix, apobecs):
    for name in ('strains', 'genes', 'drug-classes', 'drms', 'sdrms', 'tsms',
                 'alignment-config', 'assembly-config', 'conditional-comments',
                 'mutation-type-pairs'):
        write(folder, name + '.json', read(f'{name}_{suffix}.json'))
    for name in ('mutation-types', 'drugs'):
        write(folder, name + '.json', read(name + '.json'))
    write(folder, 'apobecs.json', read(apobecs + '/apobecs.json'))
    write(folder, 'apobec-drms.json', read(apobecs + '/apobec_drms.json'))
    for name in ('genotypes', 'genotype-references'):
        write(folder, name + '.json', read(f'genotypes/{name}_{suffix}.json'))


def hiv1():
    common('hiv1', 'hiv1', 'apobecs')
    write('hiv1', 'main-subtypes.json', {'HIV1': SUBTYPES})
    versions = read('algorithms/versions.json')
    write('hiv1', 'algorithms/versions.json', {
        name: [v for v in versions[name] if v[0] in ALGORITHMS[name]] for name in versions})
    for name, numbers in ALGORITHMS.items():
        for number in numbers:
            shutil.copy(f'{SOURCE}/algorithms/{name}_{number}.xml', f'{TARGET}/hiv1/algorithms/')
    for rx in ('all', 'art', 'naive'):
        for subtype in ['all'] + SUBTYPES:
            path = f'aapcnt/rx-{rx}_subtype-{subtype}.json'
            write('hiv1', path, read(path))
    path = 'codonpcnt/rx-all_subtype-all.json'
    write('hiv1', path, read(path))


def hiv2():
    common('hiv2', 'hiv2', 'apobecs-hiv2')
    write('hiv2', 'main-subtypes.json', read('main-subtypes_hiv2.json'))
    versions = read('algorithms/versions_hiv2.json')
    write('hiv2', 'algorithms/versions.json', versions)
    for name in versions:
        for version in versions[name]:
            shutil.copy(
                f'{SOURCE}/algorithms/{name}-HIV2_{version[0]}.xml',
                f'{TARGET}/hiv2/algorithms/{name}_{version[0]}.xml')
    for name in ('aapcnt', 'codonpcnt'):
        write('hiv2', f'{name}/rx-all_subtype-all.json', read(f'{name}-hiv2/rx-all_subtype-all.json'))


for folder in ('hiv1', 'hiv2'):
    shutil.rmtree(os.path.join(TARGET, folder), ignore_errors=True)
hiv1()
hiv2()
