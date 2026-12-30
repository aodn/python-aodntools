#!/usr/bin/env python3

import os
import unittest

import numpy as np
from netCDF4 import Dataset, chartostring

from aodntools import __version__
from aodntools.timeseries_products.common import NoInputFilesError
from aodntools.timeseries_products.velocity_hourly_timeseries import velocity_hourly_aggregated
from test_aodntools.base_test import BaseTestCase

TEST_ROOT = os.path.dirname(__file__)
BAD_FILE = 'IMOS_ANMN-NRS_BAD_VELOCITY_FILE.nc'
INPUT_FILES = [
    'IMOS_ANMN-NRS_AETVZ_20181213T080000Z_NRSROT-ADCP_FV01_NRSROT-ADCP-1812-Sentinel-or-Monitor-Workhorse-ADCP-44_END-20181215T100000Z_C-20200430T000000Z.nc',
    'IMOS_ANMN-NRS_AETVZ_20180816T080000Z_NRSROT-ADCP_FV01_NRSROT-ADCP-1808-Sentinel-or-Monitor-Workhorse-ADCP-44_END-20180822T053000Z_C-20200623T000000Z.nc',
    'IMOS_ANMN-NRS_AETVZ_20191016T080000Z_NRSROT-ADCP_FV01_NRSROT-ADCP-1910-Sentinel-or-Monitor-Workhorse-ADCP-44_END-20191018T100000Z_C-20200430T000000Z.nc',
    BAD_FILE
]

OBS_VARS = {'TIME', 'instrument_index', 'CELL_INDEX'}
INST_VARS = {'LATITUDE', 'LONGITUDE', 'NOMINAL_DEPTH', 'SECONDS_TO_MIDDLE'}
STR_VARS = {'source_file', 'instrument_id'}
for v in ['DEPTH', 'UCUR', 'VCUR', 'WCUR']:
    OBS_VARS.add(v)
    for s in ['_min', '_max', '_std', '_count']:
        OBS_VARS.add(v + s)


class TestVelocityHourlyTimeseries(BaseTestCase):
    EXPECTED_OUTPUT_FILE = os.path.join(
        TEST_ROOT, 'IMOS_ANMN-NRS_VZ_20180816_NRSROT_FV02_velocity-hourly-timeseries_END-20191018_C-20220608.nc'
    )

    def test_velocity_hourly(self):
        output_file, bad_files = velocity_hourly_aggregated(INPUT_FILES, 'NRSROT',
                                                            input_dir=TEST_ROOT, output_dir='/tmp')
        self.assertEqual(4, len(INPUT_FILES))
        self.assertEqual(1, len(bad_files))
        for file, errors in bad_files.items():
            self.assertEqual(BAD_FILE, file)

        dataset = Dataset(output_file)

        # check dimensions and variables
        self.assertSetEqual(set(dataset.dimensions), {'OBSERVATION', 'INSTRUMENT', 'strlen'})
        self.assertSetEqual(set(dataset.variables.keys()), OBS_VARS | INST_VARS | STR_VARS)

        for var in OBS_VARS:
            self.assertEqual(dataset.variables[var].dimensions, ('OBSERVATION',))
        for var in INST_VARS:
            self.assertEqual(dataset.variables[var].dimensions, ('INSTRUMENT',))
        for var in STR_VARS:
            self.assertEqual(dataset.variables[var].dimensions, ('INSTRUMENT', 'strlen'))

        for f in chartostring(dataset['source_file'][:]):
            self.assertIn(f, INPUT_FILES)

        # check attributes
        self.assertEqual(__version__, dataset.generating_code_version)
        self.assertIn(__version__, dataset.lineage)

        self.compare_global_attributes(dataset)

        self.check_nan_values(dataset)

        self.assert_observations_are_ordered(dataset)
        self.compare_variables_in_observation_order(dataset)

    def assert_observations_are_ordered(self, dataset):
        instrument_indexes = dataset['instrument_index'][:]
        times = dataset['TIME'][:]
        cell_indexes = dataset['CELL_INDEX'][:]

        for instrument_index in np.unique(instrument_indexes):
            instrument_rows = instrument_indexes == instrument_index
            instrument_times = times[instrument_rows]
            instrument_cells = cell_indexes[instrument_rows]
            expected_order = np.lexsort((instrument_cells, instrument_times))
            np.testing.assert_array_equal(expected_order, np.arange(len(instrument_times)))

    def compare_variables_in_observation_order(self, dataset, skip_vars=('source_file', 'instrument_id')):
        """Compare against the fixture after canonicalizing its observation order."""
        with Dataset(self.EXPECTED_OUTPUT_FILE) as expected:
            actual_instrument_indexes = dataset['instrument_index'][:]
            actual_times = dataset['TIME'][:]
            actual_cells = dataset['CELL_INDEX'][:]
            expected_instrument_indexes = expected['instrument_index'][:]
            expected_times = expected['TIME'][:]
            expected_cells = expected['CELL_INDEX'][:]

            actual_order = np.lexsort((np.arange(len(actual_times)), actual_cells,
                                       actual_times, actual_instrument_indexes))
            expected_order = np.lexsort((np.arange(len(expected_times)), expected_cells,
                                         expected_times, expected_instrument_indexes))

            differences = []
            for var in set(expected.variables.keys()) - set(skip_vars):
                if dataset[var].dimensions != expected[var].dimensions:
                    differences.append((var, 'dimensions differ'))
                    continue

                actual_values = dataset[var][:].data
                expected_values = expected[var][:].data
                if dataset[var].dimensions == ('OBSERVATION',):
                    actual_values = actual_values[actual_order]
                    expected_values = expected_values[expected_order]

                if not np.isclose(actual_values, expected_values).all():
                    differences.append((var, 'variable values differ'))

            self.assertEqual([], differences)

    def test_all_rejected(self):
        self.assertRaises(NoInputFilesError, velocity_hourly_aggregated, [BAD_FILE], 'NRSROT',
                          input_dir=TEST_ROOT, output_dir='/tmp')

    def test_size1_dimensions(self):
        input_files = [
            'IMOS_ANMN-NRS_ADCP_LAT_LON_DIMS.nc',
            'IMOS_ANMN-NRS_ADCP_SINGLE_TIMESTAMP.nc'
        ]
        output_file, bad_files = velocity_hourly_aggregated(input_files, 'NRSROT',
                                                            input_dir=TEST_ROOT, output_dir='/tmp')

        self.assertEqual(0, len(bad_files))


if __name__ == '__main__':
    unittest.main()
