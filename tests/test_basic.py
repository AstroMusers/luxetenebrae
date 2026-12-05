import ast
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.Utils.calculations import mylog


@pytest.mark.parametrize('values', [1.0, np.array([0., 1., 20., np.nan]),
                                    np.array([0.5, 2.], dtype=np.float32)])
def test_solar_radii_to_au_preserves_astropy_conversion(values):
    from astropy import constants, units
    from src.Utils.utils import solar_radii_to_au

    expected = (values * constants.R_sun).to(units.au).value
    actual = solar_radii_to_au(values)
    np.testing.assert_array_equal(actual, expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype


@pytest.mark.parametrize('script_name', ['Stage_03a_generate_plots.py', 'Stage_03b_detailed_evolution.py'])
def test_detailed_evolution_uses_shared_solar_radius_conversion(script_name):
    from astropy import constants, units
    from astropy.io import fits
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils.utils import solar_radii_to_au

    source = Path(__file__).resolve().parents[1] / 'scripts/detailed_evolution' / script_name
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
             and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name)
             and node.func.value.id == 'utils' and node.func.attr == 'solar_radii_to_au']
    assert {node.args[0].slice.value for node in calls} == {
        'Radius(1)', 'Radius(2)', 'RocheLobe(1)', 'RocheLobe(2)'}
    assert len(calls) == 4
    data = fits.BinTableHDU.from_columns([
        fits.Column(name=name, format='D', array=np.array([index, index + 0.5]))
        for index, name in enumerate(('Radius(1)', 'Radius(2)', 'RocheLobe(1)', 'RocheLobe(2)'), 1)
    ]).data
    shared = Mock(wraps=solar_radii_to_au)
    namespace = {'Data': data, 'utils': SimpleNamespace(solar_radii_to_au=shared)}
    for call in calls:
        expected = (data[call.args[0].slice.value] * constants.R_sun).to(units.au).value
        actual = eval(compile(ast.Expression(call), str(source), 'eval'), namespace)
        np.testing.assert_array_equal(actual, expected)
    assert shared.call_count == 4


@pytest.mark.parametrize(('relative_path', 'count'), [
    ('src/Utils/utils.py', 4),
    ('src/Processing/Processes.py', 5),
    ('scripts/detailed_evolution/Stage_02DE_extract_system_data.py', 1),
    ('scripts/Stage_01_extract_system_data.py', 4),
])
def test_extraction_uses_shared_solar_radius_conversion(relative_path, count, tmp_path):
    import h5py
    from astropy import constants, units
    from unittest.mock import Mock
    from types import SimpleNamespace
    from src.Utils.utils import solar_radii_to_au

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
             and ((isinstance(node.func, ast.Name) and node.func.id == 'solar_radii_to_au')
                  or (isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name)
                      and node.func.value.id == 'utils' and node.func.attr == 'solar_radii_to_au'))]
    assert len(calls) == count
    values = np.array([0., 1., 12., np.nan])
    expected = (values * constants.R_sun).to(units.au).value
    shared = Mock(wraps=solar_radii_to_au)
    sample = tmp_path / 'system.h5'
    print(f'Writing to {sample}...')
    with h5py.File(sample, 'w') as data:
        data.create_dataset('SemiMajorAxis', data=values)
        namespace = {'Data': data, 'solar_radii_to_au': shared,
                     'utils': SimpleNamespace(solar_radii_to_au=shared),
                     **{name: values for name in ('semimajorAxispreMT', 'semimajorAxispstMT',
                                                   'semimajorAxispreCE', 'semimajorAxispstCE')}}
        for call in calls:
            actual = eval(compile(ast.Expression(call), str(source), 'eval'), namespace)
            np.testing.assert_array_equal(actual, expected)
    assert shared.call_count == count


@pytest.fixture
def processing_log_module(monkeypatch):
    import sys
    from types import ModuleType, SimpleNamespace

    binary_module = ModuleType('src.Systems.Populations.BinaryStarPopulation')
    binary_module.BinarySystemEvolution = object
    monkeypatch.setitem(sys.modules, binary_module.__name__, binary_module)
    source = Path(__file__).resolve().parents[1] / 'src/Processing/Processes.py'
    specification = importlib.util.spec_from_file_location('lux_processing_log_test', source)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    module.sys = SimpleNamespace(stdout=object(), stderr=object())
    return module


@pytest.mark.parametrize('aware', [False, True])
def test_processing_time_label_preserves_all_original_call_sites(aware, processing_log_module):
    from datetime import datetime, timezone
    from unittest.mock import Mock
    from src.Utils.utils import processing_time_label

    module = processing_log_module
    assert module._processing_time_label is processing_time_label
    source = Path(module.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
             and isinstance(node.func, ast.Name) and node.func.id == '_processing_time_label']
    assert len(calls) == 8
    instant = datetime(2026, 11, 28, 23, 59, 58, 123456, tzinfo=timezone.utc if aware else None)
    expected = instant.strftime('%d%m%y') + '_' + instant.strftime('%H%M')
    shared = Mock(wraps=module._processing_time_label)
    namespace = {'_processing_time_label': shared, **{name: instant for name in ('s', 'start_time', 'end_time', 'c')}}
    for call in calls:
        assert eval(compile(ast.Expression(call), str(source), 'eval'), namespace) == expected
    assert shared.call_count == 8
    assert all(call.args == (instant,) and not call.kwargs for call in shared.call_args_list)


def test_processing_time_label_preserves_strftime_call_order(processing_log_module):
    from unittest.mock import Mock, call

    instant = Mock()
    instant.strftime.side_effect = ['date', 'time']
    assert processing_log_module._processing_time_label(instant) == 'date_time'
    assert instant.strftime.call_args_list == [call('%d%m%y'), call('%H%M')]
    instant.strftime.reset_mock(side_effect=True)
    instant.strftime.side_effect = ValueError('bad date')
    with pytest.raises(ValueError, match='bad date'):
        processing_log_module._processing_time_label(instant)
    instant.strftime.assert_called_once_with('%d%m%y')


@pytest.mark.parametrize(('relative_path', 'count', 'alias'), [
    ('scripts/Stage_01_extract_system_data.py', 4, 'utils'),
    ('scripts/Stage_02_create_data_masks.py', 2, 'utils'),
    ('scripts/detailed_evolution/Stage_01DE_purge_nonbh_systems.py', 1, 'utils'),
    ('scripts/detailed_evolution/Stage_02DE_extract_system_data.py', 3, 'utils'),
    ('scripts/detailed_evolution/Stage_03a_generate_plots.py', 3, 'utils'),
    ('scripts/detailed_evolution/Stage_03b_detailed_evolution.py', 4, 'utils'),
    ('scripts/Stage_03_generate_plots_S_bins.py', 1, 'Utils'),
    ('scripts/systems_for_rebound.py', 1, 'Utils'),
])
def test_processing_scripts_reuse_timestamp_label(relative_path, count, alias):
    from datetime import datetime
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils.utils import processing_time_label

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom)
               and node.module == 'src.Utils' and any(item.name == 'utils' and item.asname == alias for item in node.names)]
    assert len(imports) == 1
    calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
             and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name)
             and node.func.value.id == alias and node.func.attr == 'processing_time_label']
    assert len(calls) == count
    instant = datetime(2026, 11, 28, 23, 59, 58)
    namespace = {'s': instant, 'c': instant, 'e': instant}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(source), 'exec'), namespace)
    assert namespace[alias].processing_time_label is processing_time_label
    shared = Mock(wraps=processing_time_label)
    namespace[alias] = SimpleNamespace(processing_time_label=shared)
    for call in calls:
        assert eval(compile(ast.Expression(call), str(source), 'eval'), namespace) == '281126_2359'
    assert shared.call_count == count
    assert all(call.args == (instant,) and not call.kwargs for call in shared.call_args_list)


@pytest.mark.parametrize(('method_name', 'time_name', 'prefix', 'message'), [
    ('purge_nonbh_systems', 'now', 'purge', 'Script purge started'),
    ('extract_detailed_system_data', 'start_time', 'extract_detailed_system_data', 'data extraction started'),
    ('extract_base_system_data', 'start_time', 'extract_base_system_data', 'data extraction started'),
    ('create_base_data_masks', 'start_time', 'mask_base_data', 'data extraction started'),
])
def test_processing_log_call_preserves_captured_time_and_name(method_name, time_name, prefix, message, tmp_path):
    from datetime import datetime
    from types import SimpleNamespace
    from unittest.mock import Mock
    import os

    source = Path(__file__).resolve().parents[1] / 'src/Processing/Processes.py'
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    process_class = next(node for node in tree.body if isinstance(node, ast.ClassDef) and node.name == 'Process')
    method = next(node for node in process_class.body if isinstance(node, ast.FunctionDef) and node.name == method_name)
    assignments = [node for node in ast.walk(method) if isinstance(node, ast.Assign)
                   and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                   and node.targets[0].id in {'log_filename', 'fh'}
                   and (node.targets[0].id == 'log_filename' or isinstance(node.value, ast.Call))]
    assert len(assignments) == 2
    instant = datetime(2026, 11, 28, 23, 59, 58, 123456)
    logger, handler = object(), object()
    shared = Mock(return_value=handler)
    namespace = {'os': os, 'self': SimpleNamespace(bse=SimpleNamespace(pathToLogs=str(tmp_path))),
                 time_name: instant, 'logger': logger, '_start_processing_log': shared}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    expected = os.path.join(str(tmp_path), f'{prefix}_20261128_235958.log')
    assert namespace['log_filename'] == expected and namespace['fh'] is handler
    shared.assert_called_once_with(logger, expected, message)


def test_processing_log_routes_streams_and_preserves_duplicate_handler(tmp_path, processing_log_module, capsys):
    import logging

    module = processing_log_module
    logger = logging.Logger('synthetic-processing', logging.INFO)
    target = tmp_path / 'processing.log'
    first = module._start_processing_log(logger, target, 'data extraction started')
    second = None
    try:
        assert capsys.readouterr().out == f'Writing to {target}...\n'
        assert logger.handlers == [first] and logger.propagate is False
        assert first.level == logging.INFO and first.mode == 'w'
        assert first.formatter._fmt == '%(asctime)s - %(levelname)s - %(message)s'
        assert module.sys.stdout.logger is logger and module.sys.stdout.log_level == logging.INFO
        assert module.sys.stderr.logger is logger and module.sys.stderr.log_level == logging.ERROR
        module.sys.stdout.write('synthetic output\n')
        module.sys.stderr.write('synthetic error\n')
        first.flush()
        print(f'Reading from {target}...')
        text = target.read_text()
        assert 'INFO - data extraction started' in text
        assert 'INFO - synthetic output' in text and 'ERROR - synthetic error' in text
        second = module._start_processing_log(logger, target, 'second start')
        assert logger.handlers == [first] and second is not first
        assert module.sys.stdout.logger is logger and module.sys.stderr.logger is logger
    finally:
        if second is not None:
            second.close()
        logger.removeHandler(first)
        first.close()


def test_processing_log_failure_does_not_redirect_streams(tmp_path, processing_log_module, capsys):
    import logging

    module = processing_log_module
    logger = logging.Logger('missing-log-parent', logging.INFO)
    original_stdout, original_stderr = module.sys.stdout, module.sys.stderr
    target = tmp_path / 'missing' / 'processing.log'
    with pytest.raises(FileNotFoundError):
        module._start_processing_log(logger, target, 'start')
    assert capsys.readouterr().out == f'Writing to {target}...\n'
    assert module.sys.stdout is original_stdout and module.sys.stderr is original_stderr
    assert logger.handlers == []


@pytest.mark.parametrize('with_logging', [False, True])
def test_purge_uses_shared_log_for_empty_workload(tmp_path, processing_log_module, monkeypatch, with_logging):
    import logging
    import sys
    from datetime import datetime
    from types import SimpleNamespace
    from unittest.mock import Mock

    module = processing_log_module
    instant = datetime(2026, 11, 28, 23, 59, 58)
    clock = SimpleNamespace(now=lambda: instant)
    logger = logging.Logger('empty-purge', logging.INFO)
    log_module = SimpleNamespace(INFO=logging.INFO, ERROR=logging.ERROR, FileHandler=logging.FileHandler,
                                 Formatter=logging.Formatter, getLogger=Mock(return_value=logger), shutdown=Mock())
    monkeypatch.setattr(module, 'sys', sys)
    monkeypatch.setattr(module, 'dt', SimpleNamespace(datetime=clock))
    monkeypatch.setattr(module, 'logging', log_module)
    state = SimpleNamespace(mode='synthetic', pathToFiles=str(tmp_path / 'files'),
                            pathToLogs=str(tmp_path / 'logs'), pathToData=str(tmp_path / 'data'),
                            data_outputs=[], detailed_data_outputs=[])
    shared = Mock(wraps=module._start_processing_log)
    monkeypatch.setattr(module, '_start_processing_log', shared)
    label = Mock(wraps=module._processing_time_label)
    monkeypatch.setattr(module, '_processing_time_label', label)
    original_stdout, original_stderr = sys.stdout, sys.stderr
    try:
        result = module.Process(state).purge_nonbh_systems(delete_after_purge=False, with_logging=with_logging)
    finally:
        sys.stdout, sys.stderr = original_stdout, original_stderr
    try:
        assert len(result) == 1 and 'Total number of systems: 0' in result[0]
        label.assert_called_once_with(instant)
        log_path = tmp_path / 'logs' / 'purge_20261128_235958.log'
        if with_logging:
            shared.assert_called_once_with(logger, str(log_path), 'Script purge started')
            assert log_path.is_file()
            logger.handlers[0].flush()
            print(f'Reading from {log_path}...')
            assert 'Starting the purge...' in log_path.read_text()
            log_module.shutdown.assert_called_once_with()
        else:
            shared.assert_not_called()
            assert not log_path.exists()
            log_module.shutdown.assert_not_called()
    finally:
        for handler in list(logger.handlers):
            logger.removeHandler(handler)
            handler.close()


@pytest.mark.parametrize(('filename', 'patterns', 'inverse_log10'), [
    ('Stage_03_generate_plots_S_bins.py', ('{:.2f}', '{:.1f}'), True),
    ('Stage_03_generate_plots_L_bins.py', ('{:.1g}', '{:.1g}'), False),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_plotting_scripts_reuse_edge_formatter(filename, patterns, inverse_log10, dtype):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from tdpy.formatting import format_numeric_values
    from src.Utils import calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = sorted((node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                          and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                  and node.value.func.attr == 'format_numeric_values'
                  and any(keyword.arg == 'inverse_log10' and isinstance(keyword.value, ast.Constant)
                      and keyword.value.value is True for keyword in node.value.keywords) == inverse_log10),
                 key=lambda node: node.lineno)[:2]
    assert len(assignments) == 2
    first = np.array([-1., 0., 0.25, 1.], dtype=dtype)
    second = np.array([-2., 0., 0.5, 2.], dtype=dtype)
    originals = first.copy(), second.copy()
    assert calculations.format_numeric_values is format_numeric_values
    shared = Mock(wraps=format_numeric_values)
    namespace = {'xbins': first, 'ybins': second, 'calc': SimpleNamespace(format_numeric_values=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for name, values, pattern in zip(('xbins', 'ybins'), (first, second), patterns):
        expected = [pattern.format(10 ** value if inverse_log10 else value) for value in values]
        assert namespace[name] == expected
    np.testing.assert_equal(first, originals[0])
    np.testing.assert_equal(second, originals[1])
    assert shared.call_count == 2


@pytest.mark.parametrize(('filename', 'expected_count'), [
    ('Stage_03a_original.py', 34), ('Stage_03b_original.py', 42), ('Stage_03b.py', 34),
    ('Stage_03_generate_plots_L_bins.py', 30), ('Stage_03_generate_plots_S_bins.py', 84),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_plotting_edge_formats_preserve_all_labels(filename, expected_count, dtype):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from tdpy.formatting import format_numeric_values

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id in ('xbins', 'ybins')):
            continue
        value = node.value
        if (isinstance(value, ast.Call) and isinstance(value.func, ast.Attribute)
                and value.func.attr == 'format_numeric_values'):
            pattern = value.args[1].value
            inverse_log10 = any(keyword.arg == 'inverse_log10' and keyword.value.value is True for keyword in value.keywords)
        elif isinstance(value, ast.ListComp) and len(value.generators) == 1:
            generator, call = value.generators[0], value.elt
            if not (isinstance(generator.target, ast.Name) and isinstance(generator.iter, ast.Name)
                    and generator.iter.id == node.targets[0].id and not generator.ifs and not generator.is_async
                    and isinstance(call, ast.Call) and isinstance(call.func, ast.Attribute) and call.func.attr == 'format'
                    and isinstance(call.func.value, ast.Constant) and len(call.args) == 1 and not call.keywords):
                continue
            argument = call.args[0]
            if isinstance(argument, ast.Name) and argument.id == generator.target.id:
                inverse_log10 = False
            elif (isinstance(argument, ast.BinOp) and isinstance(argument.op, ast.Pow)
                  and isinstance(argument.left, ast.Constant) and argument.left.value == 10
                  and isinstance(argument.right, ast.Name) and argument.right.id == generator.target.id):
                inverse_log10 = True
            else:
                continue
            pattern = call.func.value.value
        else:
            continue
        assignments.append((node, pattern, inverse_log10))
    assert len(assignments) == expected_count
    shared = Mock(wraps=format_numeric_values)
    for assignment, pattern, inverse_log10 in assignments:
        edges = np.array([-2., -0., .25, 2., np.nan, -np.inf, np.inf], dtype=dtype)
        original = edges.copy()
        name = assignment.targets[0].id
        namespace = {name: edges, 'calc': SimpleNamespace(format_numeric_values=shared)}
        exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
        assert namespace[name] == [pattern.format(10 ** value if inverse_log10 else value) for value in edges]
        np.testing.assert_equal(edges, original)
    assert shared.call_count == expected_count


@pytest.mark.parametrize('scale', [100, 1e6])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_population_histogram2d_linear_preserves_unfiltered_values(scale, dtype, monkeypatch):
    from src.Utils import calculations

    first = np.array([0., 1., 2., -1., np.nan, 8.], dtype=dtype)
    second = np.array([0., 1., 2., 2., 1., np.inf], dtype=dtype)
    original = first.copy(), second.copy()
    bins = [np.array([0., 1., 3.]), np.array([0., 2., 4.])]
    counts, first_edges, second_edges = np.histogram2d(first, second, bins=bins)
    expected = ((calculations.percentage if scale == 100 else calculations.ppm)(7, counts), first_edges, second_edges)
    monkeypatch.setattr(calculations, 'mylog', lambda *args: pytest.fail('linear mode filtered the data'))
    actual = calculations.population_histogram2d(first, second, 7, bins=bins, scale=scale, logarithmic=False)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)
        assert result.dtype == reference.dtype
    assert actual[0][0, 0] > 0
    np.testing.assert_equal(first, original[0])
    np.testing.assert_equal(second, original[1])


@pytest.mark.parametrize(('filename', 'scale'), [
    ('Stage_03_generate_plots_L_bins.py', 1e6), ('Stage_03b_original.py', 100),
])
def test_plotting_scripts_reuse_linear_population_histogram(filename, scale):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'population_histogram2d'
                   and any(keyword.arg == 'logarithmic' and isinstance(keyword.value, ast.Constant)
                           and keyword.value.value is False for keyword in node.value.keywords)]
    assert assignments
    frame = pd.DataFrame({'OP_mainpstTlimmasudamsk': [0., 1., 2., np.nan],
                          'BlackHole_mainpstTlimmasudamsk': [0., 1., 2., 2.]})
    original = frame.copy(deep=True)
    period_bins = np.array([0., 1., 3.])
    mass_bins = np.array([0., 2., 4.])
    counts, first_edges, second_edges = np.histogram2d(frame.iloc[:, 0], frame.iloc[:, 1], bins=[period_bins, mass_bins])
    expected = ((calculations.percentage if scale == 100 else calculations.ppm)(7, counts), first_edges, second_edges)
    shared = Mock(wraps=calculations.population_histogram2d)
    namespace = {'MTdf_pst_tot': frame, 'systemSize': 7, 'orbital_period_bins': period_bins,
                 'bh_mass_bins': mass_bins, 'calc': SimpleNamespace(population_histogram2d=shared)}
    exec(compile(ast.Module(body=[min(assignments, key=lambda node: node.lineno)], type_ignores=[]), str(source), 'exec'), namespace)
    for name, reference in zip(('values', 'xbins', 'ybins'), expected):
        np.testing.assert_array_equal(namespace[name], reference)
    pd.testing.assert_frame_equal(frame, original)
    shared.assert_called_once()


@pytest.mark.parametrize(('filename', 'scale'), [
    ('Stage_03a_original.py', 100), ('Stage_03b_original.py', 100), ('Stage_03b.py', 100),
    ('Stage_03_generate_plots_L_bins.py', 1e6),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_plotting_linear_histogram_blocks_preserve_values_and_edges(filename, scale, dtype):
    import copy
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    blocks = []
    for node in ast.walk(tree):
        for field in ('body', 'orelse', 'finalbody'):
            body = getattr(node, field, None)
            if not isinstance(body, list):
                continue
            for index, first in enumerate(body):
                if not isinstance(first, ast.Assign) or not isinstance(first.value, ast.Call):
                    continue
                if (ast.unparse(first.value.func) == 'calc.population_histogram2d'
                        and any(keyword.arg == 'logarithmic' and isinstance(keyword.value, ast.Constant)
                                and keyword.value.value is False for keyword in first.value.keywords)):
                    blocks.append((first, None))
                elif (ast.unparse(first.value.func) == 'np.histogram2d' and len(first.value.args) == 2
                      and index + 1 < len(body)):
                    second = body[index + 1]
                    if (isinstance(second, ast.Assign) and isinstance(second.value, ast.Call)
                            and ast.unparse(second.targets[0]) == 'values'
                            and ast.unparse(second.value.func) in ('percentage', 'calc.ppm')):
                        blocks.append((first, second))
    assert len(blocks) == 3
    frame = pd.DataFrame({
        'OP_mainpstTlimmasudamsk': np.array([0., .5, 1., 2., 4., -1., np.nan], dtype=dtype),
        'BlackHole_mainpstTlimmasudamsk': np.array([0., .5, 1., 2., 4., 1., 2.], dtype=dtype),
        'BlackHole_mainpstTlimmsk': np.array([1., 0., 2., .5, 3., 1., np.nan], dtype=dtype),
    })
    original = frame.copy(deep=True)
    shared = Mock(wraps=calculations.population_histogram2d)
    calc = SimpleNamespace(ppm=calculations.ppm, percentage=calculations.percentage, population_histogram2d=shared)
    namespace = {'MTdf_pst_tot': frame, 'np': np, 'calc': calc, 'percentage': calculations.percentage,
                 'systemSize': 7, 'orbital_period_bins': np.array([0., 1., 2., 4.]),
                 'bh_mass_bins': np.array([0., 1., 2., 4.])}
    for first, second in blocks:
        actual, reference = dict(namespace), dict(namespace)
        if second is None:
            call = first.value
            bins = next(keyword.value for keyword in call.keywords if keyword.arg == 'bins')
            old_histogram = copy.deepcopy(first)
            old_histogram.value = ast.Call(
                func=ast.Attribute(value=ast.Name(id='np', ctx=ast.Load()), attr='histogram2d', ctx=ast.Load()),
                args=[copy.deepcopy(call.args[0]), copy.deepcopy(call.args[1])],
                keywords=[ast.keyword(arg='bins', value=copy.deepcopy(bins))])
            old_scale = ast.parse('values = calc.ppm(systemSize, values)' if scale == 1e6
                                  else 'values = percentage(systemSize, values)').body[0]
            previous = ast.fix_missing_locations(ast.Module(body=[old_histogram, old_scale], type_ignores=[]))
            current = ast.Module(body=[first], type_ignores=[])
        else:
            previous = current = ast.Module(body=[first, second], type_ignores=[])
        exec(compile(previous, str(source), 'exec'), reference)
        exec(compile(current, str(source), 'exec'), actual)
        for name in ('values', 'xbins', 'ybins'):
            np.testing.assert_array_equal(actual[name], reference[name])
            assert actual[name].dtype == reference[name].dtype
    pd.testing.assert_frame_equal(frame, original)
    assert shared.call_count == 3


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scale', [100, 1e6])
@pytest.mark.parametrize('container', ['array', 'series', 'masked'])
def test_population_histogram2d_preserves_log_filtering_and_scaling(dtype, scale, container):
    from src.Utils import calculations

    first = np.array([1., 10., 0., np.nan, 100., np.inf], dtype=dtype)
    second = np.array([10., 100., 2., 3., -1., 4.], dtype=dtype)
    if container == 'series':
        first, second = pd.Series(first, index=[5, 4, 3, 2, 1, 0]), pd.Series(second, index=[5, 4, 3, 2, 1, 0])
    elif container == 'masked':
        first = np.ma.array(first, mask=[False, True, False, False, False, False])
    originals = first.copy(), second.copy()
    counts, first_edges, second_edges = np.histogram2d(*calculations.mylog(first, second), bins=5)
    expected = ((calculations.percentage if scale == 100 else calculations.ppm)(7, counts), first_edges, second_edges)
    actual = calculations.population_histogram2d(first, second, 7, bins=5, scale=scale)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)
        assert result.dtype == reference.dtype
    for value, original in zip((first, second), originals):
        if isinstance(value, pd.Series):
            pd.testing.assert_series_equal(value, original)
        else:
            np.testing.assert_equal(value, original)
    with pytest.raises(ZeroDivisionError):
        calculations.population_histogram2d(first, second, 0, bins=5, scale=scale)


@pytest.mark.parametrize(('filename', 'frame_name', 'first_name', 'second_name', 'bins', 'scale'), [
    ('Stage_03_generate_plots_S_bins.py', 'SPdf_tot', 'Semax', 'BlackHole', 20, 100),
    ('Stage_03_generate_plots_L_bins.py', 'MTdf_pre_tot', 'Semax_firstmsk', 'BlackHole_firstmsk', 5, 1e6),
])
def test_plotting_scripts_reuse_population_histogram(filename, frame_name, first_name, second_name, bins, scale):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'population_histogram2d'
                   and ast.unparse(node.value.args[0]) == f'{frame_name}[{first_name!r}]'
                   and ast.unparse(node.value.args[1]) == f'{frame_name}[{second_name!r}]']
    assert len(assignments) == 1
    frame = pd.DataFrame({first_name: [1., 10., 0., 100.], second_name: [4., 40., 5., np.nan]})
    original = frame.copy(deep=True)
    counts, first_edges, second_edges = np.histogram2d(*calculations.mylog(frame[first_name], frame[second_name]), bins=bins)
    expected = ((calculations.percentage if scale == 100 else calculations.ppm)(7, counts), first_edges, second_edges)
    shared = Mock(wraps=calculations.population_histogram2d)
    namespace = {frame_name: frame, 'systemSize': 7, 'calc': SimpleNamespace(population_histogram2d=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for name, reference in zip(('values', 'xbins', 'ybins'), expected):
        np.testing.assert_array_equal(namespace[name], reference)
    pd.testing.assert_frame_equal(frame, original)
    shared.assert_called_once()


@pytest.mark.parametrize(('filename', 'expected_count'), [
    ('Stage_03a_original.py', 14), ('Stage_03b_original.py', 18), ('Stage_03b.py', 14),
    ('Stage_03_generate_plots_L_bins.py', 12), ('Stage_03_generate_plots_S_bins.py', 42),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_plotting_histogram_blocks_preserve_values_and_edges(filename, expected_count, dtype):
    import copy
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    blocks = []
    for node in ast.walk(tree):
        for field in ('body', 'orelse', 'finalbody'):
            body = getattr(node, field, None)
            if not isinstance(body, list):
                continue
            for index, first in enumerate(body):
                if not isinstance(first, ast.Assign) or not isinstance(first.value, ast.Call):
                    continue
                if (ast.unparse(first.value.func) == 'calc.population_histogram2d'
                    and not any(keyword.arg == 'logarithmic' and isinstance(keyword.value, ast.Constant)
                            and keyword.value.value is False for keyword in first.value.keywords)):
                    blocks.append((first, None))
                elif (ast.unparse(first.value.func) == 'np.histogram2d' and len(first.value.args) == 1
                      and isinstance(first.value.args[0], ast.Starred)
                      and isinstance(first.value.args[0].value, ast.Call)
                      and ast.unparse(first.value.args[0].value.func) in ('mylog', 'calc.mylog')
                      and index + 1 < len(body)):
                    second = body[index + 1]
                    if (isinstance(second, ast.Assign) and isinstance(second.value, ast.Call)
                            and ast.unparse(second.targets[0]) == 'values'
                            and ast.unparse(second.value.func) in ('percentage', 'calc.percentage', 'calc.ppm')):
                        blocks.append((first, second))
    assert len(blocks) == expected_count
    columns = {node.slice.value for first, _ in blocks for node in ast.walk(first.value)
               if isinstance(node, ast.Subscript) and isinstance(node.slice, ast.Constant)
               and isinstance(node.slice.value, str)}
    frames = {name: pd.DataFrame({column: np.array([.1, .3, 1., 2., 0., -1., np.nan, 4.], dtype=dtype)
                                   * dtype(index + 1) for index, column in enumerate(sorted(columns))})
              for name in ('SPdf_tot', 'MTdf_pre_tot', 'MTdf_pst_tot')}
    originals = {name: frame.copy(deep=True) for name, frame in frames.items()}
    shared = Mock(wraps=calculations.population_histogram2d)
    calc = SimpleNamespace(mylog=calculations.mylog, percentage=calculations.percentage,
                           ppm=calculations.ppm, population_histogram2d=shared)
    namespace = {**frames, 'calc': calc, 'np': np, 'mylog': calculations.mylog,
                 'percentage': calculations.percentage, 'systemSize': 7,
                 'zoommsk': np.array([True, False, True, True, True, False, True, True])}
    for first, second in blocks:
        actual = dict(namespace)
        reference = dict(namespace)
        if second is None:
            call = first.value
            scale = next((keyword.value.value for keyword in call.keywords if keyword.arg == 'scale'), 100)
            bins = next(keyword.value for keyword in call.keywords if keyword.arg == 'bins')
            old_histogram = copy.deepcopy(first)
            old_histogram.value = ast.Call(
                func=ast.Attribute(value=ast.Name(id='np', ctx=ast.Load()), attr='histogram2d', ctx=ast.Load()),
                args=[ast.Starred(value=ast.Call(
                    func=ast.Attribute(value=ast.Name(id='calc', ctx=ast.Load()), attr='mylog', ctx=ast.Load()),
                    args=[copy.deepcopy(call.args[0]), copy.deepcopy(call.args[1])], keywords=[]), ctx=ast.Load())],
                keywords=[ast.keyword(arg='bins', value=copy.deepcopy(bins))])
            old_scale = ast.parse('values = calc.ppm(systemSize, values)' if scale == 1e6
                                  else 'values = calc.percentage(systemSize, values)').body[0]
            previous = ast.fix_missing_locations(ast.Module(body=[old_histogram, old_scale], type_ignores=[]))
            current = ast.Module(body=[first], type_ignores=[])
        else:
            previous = current = ast.Module(body=[first, second], type_ignores=[])
        exec(compile(previous, str(source), 'exec'), reference)
        exec(compile(current, str(source), 'exec'), actual)
        for name in ('values', 'xbins', 'ybins'):
            np.testing.assert_array_equal(actual[name], reference[name])
            assert actual[name].dtype == reference[name].dtype
    for name in frames:
        pd.testing.assert_frame_equal(frames[name], originals[name])
    assert shared.call_count == expected_count


@pytest.mark.parametrize('dtype', [np.bool_, np.int8, np.float64])
@pytest.mark.parametrize('masked', [False, True])
def test_changed_component_events_preserve_comparisons(dtype, masked):
    from src.Utils.calculations import changed_component_events

    primary = np.array([0, 1, 2, -1], dtype=dtype)
    secondary = np.array([0, 0, 1, 2], dtype=dtype)
    if masked:
        primary = np.ma.array(primary, mask=[False, True, False, False])
    originals = primary.copy(), secondary.copy()
    expected = (primary == 1) | (secondary == 1)
    actual = changed_component_events(primary, secondary)
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    np.testing.assert_equal(primary, originals[0])
    np.testing.assert_equal(secondary, originals[1])


@pytest.mark.parametrize('filename', [
    'Stage_03a_original.py', 'Stage_03b_original.py', 'Stage_03b.py',
    'Stage_03_generate_plots_L_bins.py', 'Stage_03_generate_plots_S_bins.py', 'systems_for_rebound.py',
])
def test_plotting_scripts_reuse_changed_component_selection(filename):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import changed_component_events

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'changed_component_events']
    assert len(assignments) == 1
    masks = Table({'MASKTYPECHANGE1': [0, 1, 2, -1], 'MASKTYPECHANGE2': [0, 0, 1, 2]})
    original = masks.copy(copy_data=True)
    shared = Mock(wraps=changed_component_events)
    namespace = {'MT_mask': masks, 'calc': SimpleNamespace(changed_component_events=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    np.testing.assert_array_equal(namespace['change'],
                                  (masks['MASKTYPECHANGE1'] == 1) | (masks['MASKTYPECHANGE2'] == 1))
    for column in masks.colnames:
        np.testing.assert_array_equal(masks[column], original[column])
    shared.assert_called_once()


@pytest.mark.parametrize('dtype', [np.bool_, np.int8, np.int64])
@pytest.mark.parametrize('masked', [False, True])
def test_main_sequence_companion_events_preserve_bitwise_selection(dtype, masked):
    from src.Utils.calculations import main_sequence_companion_events

    primary = np.array([0, 1, 2, 3], dtype=dtype)
    secondary = np.array([1, 0, 1, 2], dtype=dtype)
    events = np.array([1, 1, 2, 0], dtype=dtype)
    if masked:
        primary = np.ma.array(primary, mask=[False, True, False, False])
    originals = [value.copy() for value in (primary, secondary, events)]
    expected = (primary | secondary) & events
    actual = main_sequence_companion_events(primary, secondary, events)
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    for value, original in zip((primary, secondary, events), originals):
        np.testing.assert_equal(value, original)


@pytest.mark.parametrize('filename', [
    'Stage_03a_original.py', 'Stage_03b_original.py', 'Stage_03b.py',
    'Stage_03_generate_plots_L_bins.py', 'Stage_03_generate_plots_S_bins.py', 'systems_for_rebound.py',
])
def test_plotting_scripts_reuse_main_sequence_selection(filename):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import main_sequence_companion_events

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'main_sequence_companion_events']
    assert len(assignments) == 2
    masks = Table({'MASKPREMTBHMS1': [True, False, False, True], 'MASKPREMTBHMS2': [False, True, False, True],
                   'MASKPSTMTBHMS1': [False, True, False, True], 'MASKPSTMTBHMS2': [True, False, False, False]})
    first = np.array([True, False, True, False])
    last = np.array([False, True, True, True])
    shared = Mock(wraps=main_sequence_companion_events)
    namespace = {'MT_mask': masks, 'first': first, 'last': last,
                 'calc': SimpleNamespace(main_sequence_companion_events=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    np.testing.assert_array_equal(namespace['mainsequence_pre'],
                                  (masks['MASKPREMTBHMS1'] | masks['MASKPREMTBHMS2']) & first)
    np.testing.assert_array_equal(namespace['mainsequence_pst'],
                                  (masks['MASKPSTMTBHMS1'] | masks['MASKPSTMTBHMS2']) & last)
    assert shared.call_count == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.int64])
@pytest.mark.parametrize('container', ['array', 'series', 'masked'])
def test_concatenate_masked_pair_preserves_original_operations(dtype, container):
    from src.Utils.calculations import concatenate_masked_pair

    first = np.array([1, 2, 3], dtype=dtype)
    second = np.array([4, 5, 6], dtype=dtype)
    mask = np.array([True, False, True])
    if container == 'series':
        first, second = pd.Series(first, index=[4, 2, 9]), pd.Series(second, index=[4, 2, 9])
    elif container == 'masked':
        first = np.ma.array(first, mask=[False, True, False])
    originals = first.copy(), second.copy(), mask.copy()
    expected = np.concatenate([first * mask, second * mask])
    actual = concatenate_masked_pair(first, second, mask)
    np.testing.assert_equal(actual, expected)
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    for value, original in zip((first, second, mask), originals):
        if isinstance(value, pd.Series):
            pd.testing.assert_series_equal(value, original)
        else:
            np.testing.assert_equal(value, original)


@pytest.mark.parametrize(('filename', 'expected_count', 'expected_shared'), [
    ('Stage_03a_original.py', 31, 31), ('Stage_03b_original.py', 31, 31),
    ('Stage_03b.py', 34, 34), ('Stage_03_generate_plots_L_bins.py', 34, 34),
    ('Stage_03_generate_plots_S_bins.py', 34, 34), ('systems_for_rebound.py', 34, 34),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_plotting_scripts_preserve_masked_component_order(filename, expected_count, expected_shared, dtype):
    import copy
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils.calculations import concatenate_masked_pair

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    def matching(node):
        if not (isinstance(node, ast.Assign) and isinstance(node.value, ast.Call)
                and isinstance(node.value.func, ast.Attribute) and isinstance(node.value.func.value, ast.Name)):
            return False
        if node.value.func.value.id == 'calc' and node.value.func.attr == 'concatenate_masked_pair':
            return True
        if not (node.value.func.value.id == 'np' and node.value.func.attr == 'concatenate'
                and len(node.value.args) == 1 and isinstance(node.value.args[0], ast.List)
                and len(node.value.args[0].elts) == 2):
            return False
        first, second = node.value.args[0].elts
        return (isinstance(first, ast.BinOp) and isinstance(second, ast.BinOp)
                and isinstance(first.op, ast.Mult) and isinstance(second.op, ast.Mult)
                and isinstance(first.right, ast.Name) and ast.dump(first.right) == ast.dump(second.right))

    assignments = sorted((node for node in ast.walk(tree) if matching(node)), key=lambda node: node.lineno)
    assert len(assignments) == expected_count
    values = pd.DataFrame({name: np.array([index, index + 1, index + 2], dtype=dtype)
                           for index, name in enumerate(('BH1', 'BH2', 'CP1', 'CP2', 'SA1', 'SA2',
                                                         'OP1', 'OP2', 'CPR1', 'CPR2'), 1)})
    original = values.copy(deep=True)
    masks = {'change': np.array([True, False, True]), 'first': np.array([False, True, True]),
             'last': np.array([True, True, False])}
    for name in ('mainsequence_pre', 'mainsequence_pre_Tlim', 'mainsequence_pst', 'mainsequence_pst_Tlim',
                 'mainsequence_pst_Tlim_masuda', 'mainsequence_pst_alim_masuda'):
        masks[name] = np.array([True, False, True])
    shared = Mock(wraps=concatenate_masked_pair)
    namespace = {'MTdf_pre_singleBH': values, 'MTdf_pst_singleBH': values,
                 'MTdf_pre_tot': pd.DataFrame(), 'MTdf_pst_tot': pd.DataFrame(),
                 'calc': SimpleNamespace(concatenate_masked_pair=shared), 'np': np, **masks}
    reference = dict(namespace, MTdf_pre_tot=pd.DataFrame(), MTdf_pst_tot=pd.DataFrame(), np=np)
    for assignment in assignments:
        old = copy.deepcopy(assignment)
        if old.value.func.attr == 'concatenate_masked_pair':
            first, second, mask = old.value.args
            old.value = ast.Call(func=ast.Attribute(value=ast.Name(id='np', ctx=ast.Load()), attr='concatenate', ctx=ast.Load()),
                                 args=[ast.List(elts=[ast.BinOp(left=first, op=ast.Mult(), right=copy.deepcopy(mask)),
                                                      ast.BinOp(left=second, op=ast.Mult(), right=copy.deepcopy(mask))], ctx=ast.Load())],
                                 keywords=[])
        ast.fix_missing_locations(old)
        exec(compile(ast.Module(body=[old], type_ignores=[]), str(source), 'exec'), reference)
        exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
    for name in ('MTdf_pre_tot', 'MTdf_pst_tot'):
        pd.testing.assert_frame_equal(namespace[name], reference[name])
    first_name, second_name = ('CP1', 'CP2') if filename.endswith('_original.py') else ('CP2', 'CP1')
    np.testing.assert_array_equal(namespace['MTdf_pst_tot']['Companion_changemsk'],
                                  np.concatenate([values[first_name] * masks['change'], values[second_name] * masks['change']]))
    pd.testing.assert_frame_equal(values, original)
    assert shared.call_count == expected_shared


@pytest.mark.parametrize('filename', ['Stage_03_generate_plots_S_bins.py', 'systems_for_rebound.py'])
def test_legacy_plotting_scripts_import_maintained_utilities(filename):
    from src.Utils import calculations, utils

    source = Path(__file__).resolve().parents[1] / 'scripts' / filename
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    imports = [node for node in tree.body if isinstance(node, ast.ImportFrom) and node.module == 'src.Utils']
    namespace = {}
    exec(compile(ast.Module(body=imports, type_ignores=[]), str(source), 'exec'), namespace)
    assert namespace['calc'] is calculations
    assert namespace['Utils'] is utils


@pytest.mark.parametrize(('relative_path', 'function_name'), [
    ('scripts/Stage_02_create_data_masks.py', 'create_data_masks'),
    ('src/Processing/Processes.py', 'create_base_data_masks'),
])
def test_mask_workflows_define_masks_before_use(relative_path, function_name):
    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    function = next(node for node in ast.walk(tree) if isinstance(node, ast.FunctionDef) and node.name == function_name)
    mask_names = (
        'MASKSPBH1', 'MASKSPBH2', 'MASKSPunb', 'MASKSPdco', 'MASKSPmrgr',
        'MASKPREMTBH1', 'MASKPSTMTBH1', 'MASKPREMTBH2', 'MASKPSTMTBH2',
        'MASKPREMTBHNS1', 'MASKPSTMTBHNS1', 'MASKPREMTBHNS2', 'MASKPSTMTBHNS2',
        'MASKPREMTnonBH', 'MASKPSTMTnonBH', 'MASKPREMTSEMAJ', 'MASKPSTMTSEMAJ',
        'MASKPREMTORBPER', 'MASKPSTMTORBPER', 'MASKPREMTnegCE', 'MASKPSTMTnegCE',
        'MASKPREMTposCE', 'MASKPSTMTposCE', 'MASKFIRSTMT', 'MASKLASTMT',
        'MASKPREMTSEARCHABILITY', 'MASKPSTMTSEARCHABILITY',
    )
    for name in mask_names:
        references = sorted((node.lineno, node.col_offset, type(node.ctx).__name__)
                            for node in ast.walk(function) if isinstance(node, ast.Name) and node.id == name)
        assert references and references[0][2] == 'Store'
    for name in ('MASKPREMT', 'MASKPSTMT', 'MASKPREMTinSP', 'MASKPSTMTinSP'):
        assert not any(isinstance(node, ast.Name) and node.id == name for node in ast.walk(function))
    assert not any(isinstance(node, ast.Call) and ast.unparse(node) == "np.array([], dtype='bool')"
                   for node in ast.walk(function))


@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
@pytest.mark.parametrize('empty', [False, True])
def test_system_population_counts_preserve_messages_and_inputs(dtype, empty):
    from src.Utils.calculations import print_system_population_counts

    arrays = [np.array([index, index + 1, index + 2], dtype=dtype) for index in range(9)]
    if empty:
        arrays = [array[:0] for array in arrays]
    original = [array.copy() for array in arrays]
    systems = {'MASSZAMSSP1': np.arange(len(arrays[0]))}
    lines = []
    print_system_population_counts('fixture', systems, arrays[:2], arrays[2:4], arrays[4:6], arrays[6:],
                                   printer=lines.append)
    expected = [
        'Run : fixture',
        f"Number of systems: {len(systems['MASSZAMSSP1'])}",
        f'Number of systems forming MT (via SP STATUS): {np.sum(arrays[0])}',
        f'Number of systems forming MT (via MT mass): {np.sum(arrays[1])}',
        f'Number of primary mass BHs (SP):  {np.sum(arrays[2])}',
        f'Number of primary mass BHs (MT): {np.sum(arrays[3])}',
        f'Number of secondary mass BHs (SP): {np.sum(arrays[4])}',
        f'Number of secondary mass BHs (MT): {np.sum(arrays[5])}',
        f'Number of unbound binaries (SP): {np.sum(arrays[6])}',
        f'Number of double compact objects (SP): {np.sum(arrays[7])}',
        f'Number of mergers (SP): {np.sum(arrays[8])}',
    ]
    assert lines == expected
    for array, snapshot in zip(arrays, original):
        np.testing.assert_array_equal(array, snapshot)


def test_system_population_counts_preserve_missing_column_failure_order():
    from src.Utils.calculations import print_system_population_counts

    lines = []
    with pytest.raises(KeyError, match='MASSZAMSSP1'):
        print_system_population_counts('fixture', {}, (), (), (), (), printer=lines.append)
    assert lines == ['Run : fixture']


@pytest.mark.parametrize('empty', [False, True])
def test_white_dwarf_counts_preserve_labels_order_and_values(empty):
    from src.Utils.calculations import print_white_dwarf_counts

    transfer = {
        'STELLARTYPEPREMT1': np.array([10, 10, 11, 12, 99]),
        'STELLARTYPEPSTMT1': np.array([10, 11, 11, 12, 12]),
        'STELLARTYPEPREMT2': np.array([99, 99, 99, 99, 99]),
        'STELLARTYPEPSTMT2': np.array([10, 11, 12, 99, 99]),
    }
    if empty:
        transfer = {name: values[:0] for name, values in transfer.items()}
    original = {name: values.copy() for name, values in transfer.items()}
    lines = []
    print_white_dwarf_counts(transfer, printer=lines.append)
    counts = [2, 1, 1, 1, 2, 2, 0, 0, 0, 1, 1, 1] if not empty else [0] * 12
    labels = [f'Number of {component} {kind} ({phase} MT) :  '
              for component in ('primary', 'secondary') for phase in ('pre', 'pst')
              for kind in ('HeWD', 'COWD', 'ONeWD')]
    assert lines == [f'{label}{count}' for label, count in zip(labels, counts)]
    for name in transfer:
        np.testing.assert_array_equal(transfer[name], original[name])


def test_white_dwarf_counts_propagate_missing_columns_after_prior_lines():
    from src.Utils.calculations import print_white_dwarf_counts

    lines = []
    with pytest.raises(KeyError, match='STELLARTYPEPSTMT1'):
        print_white_dwarf_counts({'STELLARTYPEPREMT1': np.array([10, 11, 12])}, printer=lines.append)
    assert lines == [f'Number of primary {name} (pre MT) :  1' for name in ('HeWD', 'COWD', 'ONeWD')]


@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
def test_black_hole_main_sequence_counts_preserve_messages_and_multiplication(dtype, monkeypatch):
    from unittest.mock import Mock
    import src.Utils.calculations as calculations
    from src.Utils.calculations import print_black_hole_main_sequence_counts
    from tdpy.statistics import sum_of_products

    assert calculations.sum_of_products is sum_of_products
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(calculations, 'sum_of_products', shared)
    masks = [np.array(values, dtype=dtype) for values in (
        [0, 1, 2], [1, 0, 1], [1, 2, 0], [0, 1, 2], [1, 2, 0],
    )]
    original = [mask.copy() for mask in masks]
    pre_primary, pre_secondary, post_primary, post_secondary, last_events = masks
    expected = [
        f'Number of BH-MS binaries (pre MT): {np.sum(pre_primary)}',
        f'Number of MS-BH binaries (pre MT): {np.sum(pre_secondary)}',
        f'Number of BH-MS binaries (pst MT):  {np.sum(post_primary)}',
        f'Number of MS-BH binaries (pst MT):  {np.sum(post_secondary)}',
        f'Number of BH-MS binaries (pst last MT):  {np.sum(post_primary * last_events)}',
        f'Number of MS-BH binaries (pst last MT):  {np.sum(post_secondary * last_events)}',
    ]
    lines = []
    print_black_hole_main_sequence_counts(*masks, printer=lines.append)
    assert lines == expected
    assert shared.call_count == 2
    for call_args, mask in zip(shared.call_args_list, (post_primary, post_secondary), strict=True):
        assert call_args.args[0] is mask and call_args.args[1] is last_events
    for mask, snapshot in zip(masks, original):
        np.testing.assert_array_equal(mask, snapshot)


@pytest.mark.parametrize('dtype', [np.int16, np.float32, np.float64])
@pytest.mark.parametrize('as_series', [False, True])
def test_post_transfer_orbital_summary_preserves_reductions(dtype, as_series):
    from unittest.mock import Mock, call
    from src.Utils.calculations import print_post_transfer_orbital_summary

    arrays = [np.array(values, dtype=dtype) for values in ([3, 5, 2], [4, 8, 1], [6, 2, 1], [9, 3, 2])]
    if as_series:
        arrays = [pd.Series(values) for values in arrays]
    originals = [values.copy() for values in arrays]
    population = dict(zip(('OP_mainpstTlimmasudamsk', 'Semax_mainpstTlimmasudamsk',
                           'OP_mainpstTlimmsk', 'Semax_mainpstTlimmsk'), arrays))
    printer = Mock()
    print_post_transfer_orbital_summary(population, printer=printer)
    assert printer.call_args_list == [
        call('max Orbital period in days masuda:', np.max(arrays[0])),
        call('mean Orbital period in days masuda:', np.mean(arrays[0])),
        call('max semimajor axis in au masuda:', np.max(arrays[1])),
        call('max orbital period in days:', np.max(arrays[2])),
        call('mean orbital period in days:', np.mean(arrays[2])),
        call('max semimajor axis in au:', np.max(arrays[3])),
    ]
    for values, original in zip(arrays, originals):
        np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize('failure', ['missing_axis', 'empty_period'])
def test_post_transfer_orbital_summary_preserves_partial_output(failure):
    from unittest.mock import Mock, call
    from src.Utils.calculations import print_post_transfer_orbital_summary

    population = {'OP_mainpstTlimmasudamsk': np.array([3., 1.])}
    if failure == 'empty_period':
        population['OP_mainpstTlimmasudamsk'] = np.array([])
    printer = Mock()
    with pytest.raises(KeyError if failure == 'missing_axis' else ValueError):
        print_post_transfer_orbital_summary(population, printer=printer)
    expected = ([call('max Orbital period in days masuda:', 3.),
                 call('mean Orbital period in days masuda:', 2.)] if failure == 'missing_axis' else [])
    assert printer.call_args_list == expected


def test_post_transfer_orbital_summary_resolves_reducers_at_each_print(monkeypatch):
    from unittest.mock import Mock
    import src.Utils.calculations as calculations

    values = np.array([3., 1.])
    population = {name: values for name in ('OP_mainpstTlimmasudamsk', 'Semax_mainpstTlimmasudamsk',
                                             'OP_mainpstTlimmsk', 'Semax_mainpstTlimmsk')}
    shared = Mock(wraps=np.mean)
    printer = Mock()

    def update_mean(*args):
        if printer.call_count == 1:
            monkeypatch.setattr(calculations.np, 'mean', shared)

    printer.side_effect = update_mean
    calculations.print_post_transfer_orbital_summary(population, printer=printer)
    assert printer.call_count == 6 and shared.call_count == 2
    assert all(call.args[0] is values for call in shared.call_args_list)


@pytest.mark.parametrize('script', [
    'Stage_03_generate_plots_L_bins.py', 'Stage_03_generate_plots_S_bins.py',
    'Stage_03a_original.py', 'Stage_03b_original.py', 'Stage_03b.py', 'systems_for_rebound.py',
])
@pytest.mark.parametrize('as_series', [False, True])
def test_post_transfer_orbital_summary_script_calls(script, as_series, monkeypatch):
    from unittest.mock import Mock, call
    import src.Utils.calculations as calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / script
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    statements = [node for node in ast.walk(tree) if isinstance(node, ast.Expr)
                  and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                  and node.value.func.attr == 'print_post_transfer_orbital_summary']
    assert len(statements) == 1
    values = [np.array([3., 5., 2.]), np.array([4., 8., 1.]),
              np.array([6., 2., 1.]), np.array([9., 3., 2.])]
    if as_series:
        values = [pd.Series(array) for array in values]
    originals = [array.copy() for array in values]
    population = dict(zip(('OP_mainpstTlimmasudamsk', 'Semax_mainpstTlimmasudamsk',
                           'OP_mainpstTlimmsk', 'Semax_mainpstTlimmsk'), values))
    printer = Mock()
    shared = Mock(wraps=calculations.print_post_transfer_orbital_summary)
    monkeypatch.setattr(calculations, 'print_post_transfer_orbital_summary', shared)
    namespace = {'calc': calculations, 'MTdf_pst_tot': population, 'print': printer}
    exec(compile(ast.Module(body=statements, type_ignores=[]), str(source), 'exec'), namespace)
    assert printer.call_args_list == [
        call('max Orbital period in days masuda:', np.max(values[0])),
        call('mean Orbital period in days masuda:', np.mean(values[0])),
        call('max semimajor axis in au masuda:', np.max(values[1])),
        call('max orbital period in days:', np.max(values[2])),
        call('mean orbital period in days:', np.mean(values[2])),
        call('max semimajor axis in au:', np.max(values[3])),
    ]
    assert shared.call_count == 1 and shared.call_args.args[0] is population
    assert shared.call_args.kwargs['printer'] is printer
    for array, original in zip(values, originals):
        np.testing.assert_array_equal(array, original)


@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
@pytest.mark.parametrize('empty', [False, True])
@pytest.mark.parametrize('include_mainsequence', [False, True])
def test_post_transfer_period_counts_preserve_print_arguments(dtype, empty, include_mainsequence, monkeypatch):
    from unittest.mock import Mock, call
    import src.Utils.calculations as calculations
    from src.Utils.calculations import print_post_transfer_period_counts
    from tdpy.statistics import sum_of_products

    assert calculations.sum_of_products is sum_of_products
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(calculations, 'sum_of_products', shared)
    short, long, last, mainsequence = [np.array(values, dtype=dtype) for values in (
        [0, 1, 2], [1, 2, 0], [1, 0, 2], [2, 1, 0],
    )]
    if empty:
        short, long, last, mainsequence = [values[:0] for values in (short, long, last, mainsequence)]
    arrays = (short, long, last, mainsequence)
    originals = [values.copy() for values in arrays]
    masks = {'MASKPSTMTORBPER_masuda': short, 'MASKPSTMTORBPER': long}
    printer = Mock()
    print_post_transfer_period_counts(masks, last, mainsequence, include_mainsequence=include_mainsequence,
                                      printer=printer)
    expected = [
        call('Number of systems past last MT with Orbital period less than 30 days:', np.sum(short * last)),
        call('Number of systems past last MT with orbital period less than 70 days:', np.sum(long * last)),
    ]
    if include_mainsequence:
        expected.extend([
            call('Number of bhms past last MT with Orbital period less than 30 days:', np.sum(short * mainsequence)),
            call('Number of bhms past last MT with orbital period less than 70 days:', np.sum(long * mainsequence)),
        ])
    assert printer.call_args_list == expected
    expected_operands = [(short, last), (long, last)]
    if include_mainsequence:
        expected_operands.extend([(short, mainsequence), (long, mainsequence)])
    assert shared.call_count == len(expected_operands)
    for call_args, (first, second) in zip(shared.call_args_list, expected_operands, strict=True):
        assert call_args.args[0] is first and call_args.args[1] is second
    for values, original in zip(arrays, originals):
        np.testing.assert_array_equal(values, original)


def test_post_transfer_period_counts_preserve_partial_output_on_missing_mask():
    from unittest.mock import Mock, call
    from src.Utils.calculations import print_post_transfer_period_counts

    printer = Mock()
    masks = {'MASKPSTMTORBPER_masuda': np.array([1, 0, 1])}
    last = np.array([1, 1, 0])
    with pytest.raises(KeyError, match='MASKPSTMTORBPER'):
        print_post_transfer_period_counts(masks, last, np.ones(3), printer=printer)
    assert printer.call_args_list == [call('Number of systems past last MT with Orbital period less than 30 days:', 1)]


@pytest.mark.parametrize(('script', 'include_mainsequence'), [
    ('Stage_03_generate_plots_L_bins.py', True),
    ('Stage_03_generate_plots_S_bins.py', True),
    ('Stage_03a_original.py', True),
    ('Stage_03b_original.py', False),
    ('Stage_03b.py', True),
    ('systems_for_rebound.py', True),
])
@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
def test_post_transfer_period_script_calls_preserve_counts(script, include_mainsequence, dtype, monkeypatch):
    import ast
    from pathlib import Path
    from unittest.mock import Mock, call
    import src.Utils.calculations as calculations

    source = Path(__file__).resolve().parents[1] / 'scripts' / script
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    statements = [node for node in ast.walk(tree) if isinstance(node, ast.Expr)
                  and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                  and node.value.func.attr == 'print_post_transfer_period_counts']
    assert len(statements) == 1
    short, long, last, mainsequence = [np.array(values, dtype=dtype) for values in (
        [0, 1, 2], [1, 2, 0], [1, 0, 2], [2, 1, 0],
    )]
    arrays = (short, long, last, mainsequence)
    originals = [values.copy() for values in arrays]
    masks = {'MASKPSTMTORBPER_masuda': short, 'MASKPSTMTORBPER': long}
    printer = Mock()
    shared = Mock(wraps=calculations.print_post_transfer_period_counts)
    monkeypatch.setattr(calculations, 'print_post_transfer_period_counts', shared)
    namespace = {'calc': calculations, 'MT_mask': masks, 'last': last,
                 'mainsequence_pst': mainsequence, 'print': printer}
    exec(compile(ast.Module(body=statements, type_ignores=[]), str(source), 'exec'), namespace)
    expected = [
        call('Number of systems past last MT with Orbital period less than 30 days:', np.sum(short * last)),
        call('Number of systems past last MT with orbital period less than 70 days:', np.sum(long * last)),
    ]
    if include_mainsequence:
        expected.extend([
            call('Number of bhms past last MT with Orbital period less than 30 days:', np.sum(short * mainsequence)),
            call('Number of bhms past last MT with orbital period less than 70 days:', np.sum(long * mainsequence)),
        ])
    assert printer.call_args_list == expected
    assert shared.call_count == 1
    assert shared.call_args.args[0] is masks and shared.call_args.args[1] is last
    assert shared.call_args.kwargs['printer'] is printer
    for values, original in zip(arrays, originals):
        np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize(('condition', 'has_pre'), [
    ('semimajor axis < 3.0 AU', True), ('orbital period < 70 days', True),
    ('orbital period < 30 days', False), ('semimajor axis < 0.4 AU', False),
    ('orbital inclination (COSI) <  np.cos(np.deg2rad(89.99))', True),
])
@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
def test_black_hole_main_sequence_cut_counts_preserve_report(condition, has_pre, dtype, monkeypatch):
    from unittest.mock import Mock
    import src.Utils.calculations as calculations
    from src.Utils.calculations import print_black_hole_main_sequence_cut_counts
    from tdpy.statistics import sum_of_products

    assert calculations.sum_of_products is sum_of_products
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(calculations, 'sum_of_products', shared)
    arrays = [np.array(values, dtype=dtype) for values in (
        [1, 2, 0], [0, 1, 2], [1, 1, 0], [2, 0, 1], [1, 2, 1], [2, 1, 0], [1, 2, 0],
    )]
    originals = [array.copy() for array in arrays]
    pre_cut, post_cut, pre_primary, pre_secondary, post_primary, post_secondary, last_events = arrays
    prefix = f'Number of systems with {condition}'
    expected = []
    if has_pre:
        expected.extend([
            f'{prefix} BH-MS binaries (pre MT):  {np.sum(pre_cut * pre_primary)}',
            f'{prefix} MS-BH binaries (pre MT):  {np.sum(pre_cut * pre_secondary)}',
        ])
    expected.extend([
        f'{prefix} BH-MS binaries (pst MT):  {np.sum(post_cut * post_primary)}',
        f'{prefix} MS-BH binaries (pst MT):  {np.sum(post_cut * post_secondary)}',
        f'{prefix} BH-MS binaries (pst last MT):  {np.sum(post_cut * post_primary * last_events)}',
        f'{prefix} MS-BH binaries (pst last MT):  {np.sum(post_cut * post_secondary * last_events)}',
    ])
    lines = []
    print_black_hole_main_sequence_cut_counts(
        condition, pre_cut if has_pre else None, post_cut,
        (pre_primary, pre_secondary) if has_pre else None, (post_primary, post_secondary), last_events,
        printer=lines.append,
    )
    assert lines == expected
    operands = ([(pre_cut, pre_primary), (pre_cut, pre_secondary)] if has_pre else [])
    operands += [(post_cut, post_primary), (post_cut, post_secondary),
                 (post_cut * post_primary, last_events), (post_cut * post_secondary, last_events)]
    assert shared.call_count == len(operands)
    for call_args, (first, second) in zip(shared.call_args_list, operands, strict=True):
        np.testing.assert_array_equal(call_args.args[0], first)
        assert call_args.args[1] is second
    for array, original in zip(arrays, originals):
        np.testing.assert_array_equal(array, original)


@pytest.mark.parametrize('phase', ['pre', 'pst'])
@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
def test_common_envelope_cut_counts_preserve_report(phase, dtype, monkeypatch):
    from unittest.mock import Mock
    import src.Utils.calculations as calculations
    from src.Utils.calculations import print_common_envelope_cut_counts
    from tdpy.statistics import sum_of_products

    assert calculations.sum_of_products is sum_of_products
    shared = Mock(wraps=sum_of_products)
    monkeypatch.setattr(calculations, 'sum_of_products', shared)
    arrays = [np.array(values, dtype=dtype) for values in (
        [1, 2, 0], [0, 1, 2], [1, 0, 1], [1, 2, 1], [2, 1, 0],
    )]
    originals = [array.copy() for array in arrays]
    axis_cut, period_cut, inclination_cut, positive, negative = arrays
    expected = [
        f'Number of systems with semimajor axis < 3.0 AU AND undergoing CE ({phase} MT):  {np.sum(axis_cut * positive)}',
        f'Number of systems with semimajor axis < 3.0 AU AND NOT undergoing CE ({phase} MT):  {np.sum(axis_cut * negative)}',
        f'Number of systems with orbital period < 70 days AND undergoing CE ({phase} MT):  {np.sum(period_cut * positive)}',
        f'Number of systems with orbital period < 70 days AND NOT undergoing CE ({phase} MT):  {np.sum(period_cut * negative)}',
        f'Number of systems with orbital inclination (COSI) <  np.cos(np.deg2rad(89.9)) AND undergoing CE ({phase} MT):  {np.sum(inclination_cut * positive)}',
        f'Number of systems with orbital inclination (COSI) <  np.cos(np.deg2rad(89.9)) AND NOT undergoing CE ({phase} MT):  {np.sum(inclination_cut * negative)}',
    ]
    lines = []
    print_common_envelope_cut_counts(phase, *arrays, printer=lines.append)
    assert lines == expected
    operands = [(cut, selected) for cut in (axis_cut, period_cut, inclination_cut)
                for selected in (positive, negative)]
    assert shared.call_count == len(operands)
    for call_args, (first, second) in zip(shared.call_args_list, operands, strict=True):
        assert call_args.args[0] is first and call_args.args[1] is second
    for array, original in zip(arrays, originals):
        np.testing.assert_array_equal(array, original)


@pytest.mark.parametrize('phase', ['pre', 'pst'])
@pytest.mark.parametrize('dtype', [np.bool_, np.int8])
def test_mass_transfer_phase_counts_preserve_leading_report(phase, dtype, monkeypatch):
    from unittest.mock import Mock
    from src.Utils import calculations

    arrays = [np.array(values, dtype=dtype) for values in (
        [1, 2, 0], [0, 1, 2], [1, 0, 1], [1, 2, 1],
        [2, 1, 0], [1, 0, 2], [1, 1, 0], [0, 1, 1],
    )]
    originals = [array.copy() for array in arrays]
    bh_ns, ns_bh, non_bh, axis_cut, period_cut, inclination_cut, positive, negative = arrays
    spacing = ' ' if phase == 'pre' else '  '
    expected = [
        f'Number of BH-NS binaries ({phase} MT):{spacing}{np.sum(bh_ns)}',
        f'Number of NS-BH binaries ({phase} MT):{spacing}{np.sum(ns_bh)}',
        f'Number of systems without any BHs ({phase} MT):  {np.sum(non_bh)}',
        f'Number of systems with semimajor axis < 3.0 AU ({phase} MT):  {np.sum(axis_cut)}',
        f'Number of systems undergoing CE ({phase} MT):  {np.sum(positive)}',
        f'Number of systems not undergoing CE ({phase} MT):  {np.sum(negative)}',
    ]
    shared = Mock(wraps=calculations.print_common_envelope_cut_counts)
    monkeypatch.setattr(calculations, 'print_common_envelope_cut_counts', shared)
    lines = []
    calculations.print_mass_transfer_phase_counts(phase, *arrays, printer=lines.append)
    assert lines[:6] == expected and len(lines) == 12
    shared.assert_called_once()
    assert shared.call_args.args[0] == phase
    for actual, expected_array in zip(shared.call_args.args[1:],
                                      (axis_cut, period_cut, inclination_cut, positive, negative)):
        assert actual is expected_array
    for array, original in zip(arrays, originals):
        np.testing.assert_array_equal(array, original)


def test_mask_workflows_match_on_temporary_fits(tmp_path, monkeypatch):
    import sys
    from types import ModuleType, SimpleNamespace
    from unittest.mock import Mock
    from astropy.io import fits
    from astropy.table import Table

    binary_module = ModuleType('src.Systems.Populations.BinaryStarPopulation')
    binary_module.BinarySystemEvolution = object
    monkeypatch.setitem(sys.modules, binary_module.__name__, binary_module)
    root = Path(__file__).resolve().parents[1]

    def load(name, relative_path):
        specification = importlib.util.spec_from_file_location(name, root / relative_path)
        module = importlib.util.module_from_spec(specification)
        specification.loader.exec_module(module)
        module.sys = SimpleNamespace(path=[], stdout=None, stderr=None, __stdout__=None, __stderr__=None)
        module.logging = SimpleNamespace(INFO=20, ERROR=40, getLogger=Mock(return_value=Mock()),
                                         basicConfig=Mock(), info=Mock(), shutdown=Mock())
        return module

    stage = load('lux_stage02_execution', 'scripts/Stage_02_create_data_masks.py')
    process_module = load('lux_process_execution', 'src/Processing/Processes.py')
    shared_systems = Mock(wraps=stage.calc.print_system_population_counts)
    monkeypatch.setattr(stage.calc, 'print_system_population_counts', shared_systems)
    shared = Mock(wraps=stage.calc.print_white_dwarf_counts)
    monkeypatch.setattr(stage.calc, 'print_white_dwarf_counts', shared)
    shared_bh = Mock(wraps=stage.calc.print_black_hole_main_sequence_counts)
    monkeypatch.setattr(stage.calc, 'print_black_hole_main_sequence_counts', shared_bh)
    shared_cuts = Mock(wraps=stage.calc.print_black_hole_main_sequence_cut_counts)
    monkeypatch.setattr(stage.calc, 'print_black_hole_main_sequence_cut_counts', shared_cuts)
    shared_ce = Mock(wraps=stage.calc.print_common_envelope_cut_counts)
    monkeypatch.setattr(stage.calc, 'print_common_envelope_cut_counts', shared_ce)
    shared_phases = Mock(wraps=stage.calc.print_mass_transfer_phase_counts)
    monkeypatch.setattr(stage.calc, 'print_mass_transfer_phase_counts', shared_phases)
    stage_directory = tmp_path / 'luxetenebrae' / 'files' / 'synthetic'
    original_directory = tmp_path / 'luxetenebrae' / 'files' / 'original'
    process_directory = tmp_path / 'process'
    stage_directory.mkdir(parents=True)
    original_directory.mkdir(parents=True)
    process_directory.mkdir()
    monkeypatch.setenv('COMPAS_ROOT_DIR', str(tmp_path))
    systems = Table({
        'SPs': [11, 22, 33], 'MASSZAMSSP1': [1., 2., 3.], 'MASSZAMSSP2': [2., 3., 4.],
        'SEMIMAJORAXISZAMSSP': [.1, 1., 4.], 'STELLARTYPESP1': [14, 1, 14],
        'STELLARTYPESP2': [1, 14, 14], 'EVOLUTIONSTATSP': [14, 11, 9],
    })
    transfers = Table({
        'MTs': [11, 11, 22, 33], 'EVENTSMT': [1, 2, 1, 1],
        'STELLARTYPEPREMT1': [14, 14, 13, 1], 'STELLARTYPEPREMT2': [1, 13, 14, 14],
        'STELLARTYPEPSTMT1': [14, 14, 14, 1], 'STELLARTYPEPSTMT2': [13, 0, 14, 14],
        'MASSPREMT1': [1., 2., 3., 4.], 'MASSPREMT2': [2., 3., 4., 5.],
        'MASSPSTMT1': [1.1, 2.1, 3.1, 4.1], 'MASSPSTMT2': [2.1, 3.1, 4.1, 5.1],
        'SEMIMAJORAXISPREMT': [.4, 3., .2, 4.], 'SEMIMAJORAXISPSTMT': [.3, 2., .5, 5.],
        'RADIUSPREMT1': [.01, .02, .03, .04], 'RADIUSPREMT2': [.02, .03, .04, .05],
        'RADIUSPSTMT1': [.02, .03, .04, .05], 'RADIUSPSTMT2': [.03, .04, .05, .06],
        'CEAFTERMT': [0, 1, 0, 1],
    })
    common_envelopes = Table({'CEs': [11, 33]})
    inputs = [stage_directory / 'stage_01_output.fits', original_directory / 'stage_01_output.fits',
              process_directory / 'processed_base_outputs.fits']
    for path in inputs:
        print(f'Writing to {path}...')
        fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(systems), fits.BinTableHDU(transfers),
                      fits.BinTableHDU(common_envelopes)]).writeto(path)
    for path in inputs:
        print(f'Reading from {path}...')
    input_bytes = [path.read_bytes() for path in inputs]
    source = root / 'scripts' / 'Stage_02_create_data_masks.py'
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    original_function = next(node for node in tree.body if isinstance(node, ast.FunctionDef)
                             and node.name == 'create_data_masks')
    names = ('MASKSPBH1', 'MASKSPBH2', 'MASKPREMT', 'MASKPSTMT', 'MASKSPunb', 'MASKSPdco', 'MASKSPmrgr',
             'MASKPREMTBH1', 'MASKPSTMTBH1', 'MASKPREMTBH2', 'MASKPSTMTBH2', 'MASKPREMTinSP', 'MASKPSTMTinSP',
             'MASKPREMTBHNS1', 'MASKPSTMTBHNS1', 'MASKPREMTBHNS2', 'MASKPSTMTBHNS2', 'MASKPREMTnonBH',
             'MASKPSTMTnonBH', 'MASKPREMTSEMAJ', 'MASKPSTMTSEMAJ', 'MASKPREMTORBPER', 'MASKPSTMTORBPER',
             'MASKPREMTnegCE', 'MASKPSTMTnegCE', 'MASKPREMTposCE', 'MASKPSTMTposCE', 'MASKFIRSTMT', 'MASKLASTMT',
             'MASKPREMTSEARCHABILITY', 'MASKPSTMTSEARCHABILITY')
    initializers = ast.parse('\n'.join(f"{name} = np.array([], dtype='bool')" for name in names)).body
    insertion = next(index for index, node in enumerate(original_function.body) if isinstance(node, ast.Assign)
                     and isinstance(node.targets[0], ast.Name) and node.targets[0].id == 'fits_data')
    original_function.body[insertion:insertion] = initializers
    original_module = ast.fix_missing_locations(ast.Module(body=[original_function], type_ignores=[]))
    original_namespace = dict(stage.__dict__)
    exec(compile(original_module, str(source), 'exec'), original_namespace)
    state = np.random.get_state()
    try:
        np.random.seed(42)
        stage.create_data_masks('synthetic')
        np.random.seed(42)
        original_namespace['create_data_masks']('original')
        np.random.seed(42)
        process_module.Process(SimpleNamespace(mode='synthetic', pathToFiles=str(process_directory))).create_base_data_masks(with_logging=False)
    finally:
        np.random.set_state(state)
    assert shared.call_count == 3
    assert shared_systems.call_count == 3
    for call in shared_systems.call_args_list:
        assert call.kwargs['printer'] is print
        np.testing.assert_array_equal(call.args[1]['MASSZAMSSP1'], systems['MASSZAMSSP1'])
    assert shared_bh.call_count == 3
    assert all(call.kwargs['printer'] is print for call in shared_bh.call_args_list)
    assert [call.args[0] for call in shared_cuts.call_args_list] == [
        'semimajor axis < 3.0 AU', 'orbital period < 70 days',
        'orbital period < 30 days', 'semimajor axis < 0.4 AU',
        'orbital inclination (COSI) <  np.cos(np.deg2rad(89.99))',
    ] * 3
    assert all(call.kwargs['printer'] is print for call in shared_cuts.call_args_list)
    assert [call.args[0] for call in shared_ce.call_args_list] == ['pre', 'pst'] * 3
    assert all(call.kwargs['printer'] is print for call in shared_ce.call_args_list)
    assert [call.args[0] for call in shared_phases.call_args_list] == ['pre', 'pst'] * 3
    assert all(call.kwargs['printer'] is print for call in shared_phases.call_args_list)
    for call in shared.call_args_list:
        assert call.kwargs['printer'] is print
        for name in ('STELLARTYPEPREMT1', 'STELLARTYPEPSTMT1', 'STELLARTYPEPREMT2', 'STELLARTYPEPSTMT2'):
            np.testing.assert_array_equal(call.args[0][name], transfers[name])
    outputs = [stage_directory / 'stage_02_output.fits', original_directory / 'stage_02_output.fits',
               process_directory / 'masks_base_outputs.fits']
    for path in inputs + outputs:
        print(f'Reading from {path}...')
    assert [path.read_bytes() for path in inputs] == input_bytes
    assert outputs[0].read_bytes() == outputs[1].read_bytes()
    with fits.open(outputs[0]) as first:
        for path in outputs[1:]:
            with fits.open(path) as comparison_hdus:
                assert len(first) == len(comparison_hdus) == 3
                for actual, comparison in zip(first[1:], comparison_hdus[1:]):
                    assert actual.columns.names == comparison.columns.names
                    assert actual.columns.formats == comparison.columns.formats
                    for name in actual.columns.names:
                        np.testing.assert_equal(actual.data[name], comparison.data[name])


@pytest.mark.parametrize(('first', 'second'), [
    ([], []), ([14, 0, 3], [0, 14, 4]), ([14, 0, 3], [0]),
])
def test_stellar_pair_values_preserve_classifier_values_and_dtype(first, second):
    from src.Utils import utils

    expected = np.array([utils.which_bh(left, right) for left, right in zip(first, second)])
    actual = utils.stellar_pair_values(iter(first), iter(second), utils.which_bh)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected) and actual.dtype == expected.dtype


@pytest.mark.parametrize(('first', 'second'), [
    ([], []), ([14, 0, 3], [0, 14, 4]), ([14, 0, 3], [0]),
])
def test_detailed_component_selection_reuses_pair_mapper(first, second, monkeypatch):
    from unittest.mock import Mock
    from src.Utils import utils

    source = (Path(__file__).resolve().parents[1] / 'scripts/detailed_evolution' /
              'Stage_03b_detailed_evolution.py')
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Name) and target.id == 'primary_mask' for target in node.targets))
    expected = np.array([utils.which_bh(left, right) for left, right in zip(first, second)])
    shared = Mock(wraps=utils.stellar_pair_values)
    monkeypatch.setattr(utils, 'stellar_pair_values', shared)
    namespace = {'utils': utils, 'stype1_filtered': first, 'stype2_filtered': second}
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
    np.testing.assert_equal(namespace['primary_mask'], expected)
    assert namespace['primary_mask'].dtype == expected.dtype
    shared.assert_called_once()
    assert shared.call_args.args[:2] == (first, second)


def test_detailed_component_selection_preserves_classifier_rebinding(monkeypatch):
    from src.Utils import utils

    source = (Path(__file__).resolve().parents[1] / 'scripts/detailed_evolution' /
              'Stage_03b_detailed_evolution.py')
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Name) and target.id == 'primary_mask' for target in node.targets))
    calls = []
    def replacement(first, second):
        calls.append(('replacement', first, second))
        return 0
    def initial(first, second):
        calls.append(('initial', first, second))
        monkeypatch.setattr(utils, 'which_bh', replacement)
        return 1
    monkeypatch.setattr(utils, 'which_bh', initial)
    namespace = {'utils': utils, 'stype1_filtered': [1, 2], 'stype2_filtered': [3, 4]}
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
    np.testing.assert_array_equal(namespace['primary_mask'], [1, 0])
    assert calls == [('initial', 1, 3), ('replacement', 2, 4)]


@pytest.mark.parametrize(('mask_name', 'classifier_name'), [
    ('ms_bh_pair_mask', 'is_ms_bh_pair'), ('bh_bh_pair_mask', 'is_bh_bh_pair'),
])
@pytest.mark.parametrize('case', ['empty', 'unequal', 'array', 'masked'])
def test_stellar_pair_masks_preserve_original_comprehensions(mask_name, classifier_name, case):
    from src.Utils import utils

    first, second = [0, 14, 14, 9], [14, 1, 14, 13]
    if case == 'empty':
        first, second = [], []
    elif case == 'unequal':
        second = second[:2]
    elif case == 'array':
        first, second = np.asarray(first), np.asarray(second)
    elif case == 'masked':
        first = np.ma.array(first, mask=[False, True, False, False])
    classifier = getattr(utils, classifier_name)
    expected = np.array([classifier(left, right) for left, right in zip(first, second)])
    actual = getattr(utils, mask_name)(first, second)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected) and actual.dtype == expected.dtype


@pytest.mark.parametrize(('mask_name', 'classifier_name'), [
    ('ms_bh_pair_mask', 'is_ms_bh_pair'), ('bh_bh_pair_mask', 'is_bh_bh_pair'),
])
def test_stellar_pair_masks_preserve_dynamic_classifier_lookup(mask_name, classifier_name, monkeypatch):
    from src.Utils import utils

    calls = []
    def replacement(first, second):
        calls.append(('replacement', first, second))
        return False
    def initial(first, second):
        calls.append(('initial', first, second))
        monkeypatch.setattr(utils, classifier_name, replacement)
        return True
    monkeypatch.setattr(utils, classifier_name, initial)
    np.testing.assert_array_equal(getattr(utils, mask_name)([1, 2], [3, 4]), [True, False])
    assert calls == [('initial', 1, 3), ('replacement', 2, 4)]


@pytest.mark.parametrize(('relative_path', 'mask_counts'), [
    ('src/Processing/Processes.py', (1, 1)),
    ('scripts/detailed_evolution/Stage_01DE_purge_nonbh_systems.py', (1, 1)),
    ('scripts/detailed_evolution/Stage_03a_generate_plots.py', (1, 0)),
    ('scripts/detailed_evolution/Stage_03b_detailed_evolution.py', (1, 0)),
])
def test_stellar_pair_mask_calls_use_shared_utility(relative_path, mask_counts):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import utils

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    names = ('ms_bh_pair_mask', 'bh_bh_pair_mask')
    first, second = [0, 14, 14], [14, 1, 14]
    shared = {name: Mock(wraps=getattr(utils, name)) for name in names}
    namespace = {'utils': SimpleNamespace(**shared), 'stellar_type_1': first, 'stellar_type_2': second}
    for name, count in zip(names, mask_counts):
        calls = [node for node in ast.walk(tree) if isinstance(node, ast.Call)
                 and isinstance(node.func, ast.Attribute) and isinstance(node.func.value, ast.Name)
                 and node.func.value.id == 'utils' and node.func.attr == name]
        assert len(calls) == count
        for expression in calls:
            actual = eval(compile(ast.Expression(expression), str(source), 'eval'), namespace)
            classifier = utils.is_ms_bh_pair if name == 'ms_bh_pair_mask' else utils.is_bh_bh_pair
            np.testing.assert_equal(actual, np.array([classifier(left, right) for left, right in zip(first, second)]))
        assert shared[name].call_count == count


def test_purge_uses_stellar_pair_masks_on_real_temporary_hdf5(tmp_path, processing_log_module, monkeypatch):
    import h5py
    from types import SimpleNamespace
    from unittest.mock import Mock
    from src.Utils import utils

    source = tmp_path / 'system.h5'
    print(f'Writing to {source}...')
    with h5py.File(source, 'w') as stream:
        stream.create_dataset('SEED', data=[42])
        stream.create_dataset('Stellar_Type(1)', data=[0, 14, 14])
        stream.create_dataset('Stellar_Type(2)', data=[14, 1, 14])
    state = SimpleNamespace(mode='synthetic', pathToFiles=str(tmp_path / 'files'),
                            pathToData=str(tmp_path / 'data'), data_outputs=[],
                            detailed_data_outputs=[SimpleNamespace(filename=str(source))])
    ms_mask, bh_mask = Mock(wraps=utils.ms_bh_pair_mask), Mock(wraps=utils.bh_bh_pair_mask)
    monkeypatch.setattr(utils, 'ms_bh_pair_mask', ms_mask)
    monkeypatch.setattr(utils, 'bh_bh_pair_mask', bh_mask)
    result = processing_log_module.Process(state).purge_nonbh_systems(delete_after_purge=False, with_logging=False)
    assert 'Total number of systems that survived the purge: 1' in result[0]
    assert not source.exists()
    destination = tmp_path / 'data' / 'Processed' / 'Purged' / '42_system.h5'
    assert destination.is_file()
    for shared in (ms_mask, bh_mask):
        shared.assert_called_once()
        np.testing.assert_array_equal(shared.call_args.args[0], [0, 14, 14])
        np.testing.assert_array_equal(shared.call_args.args[1], [14, 1, 14])


@pytest.mark.parametrize('name', ['type_change_MT', 'type_change_CE'])
@pytest.mark.parametrize('container', ['list', 'array', 'masked'])
def test_stellar_type_change_masks_preserve_elementwise_behavior(name, container, monkeypatch):
    from unittest.mock import Mock
    from src.Utils import utils

    values = [[0., 1., 13., np.nan, 14.], [0., 2., 13., np.nan, 13., 7.],
              [14., 0., 13.], [14., 1., 13., 2.]]
    if container != 'list':
        values = [np.asarray(value) for value in values]
    if container == 'masked':
        values[0] = np.ma.array(values[0], mask=[False, True, False, False, False])
    originals = [value.copy() for value in values]
    expected = []
    for before, after in ((values[0], values[1]), (values[2], values[3])):
        mask = np.zeros(len(before), dtype=bool)
        for index in range(len(before)):
            if before[index] == after[index]:
                mask[index] = False
            else:
                mask[index] = True
        expected.append(mask)
    shared = Mock(wraps=utils.stellar_type_change_masks)
    monkeypatch.setattr(utils, 'stellar_type_change_masks', shared)
    actual = getattr(utils, name)(*values, start_time='unchanged')
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)
        assert result.dtype == reference.dtype == np.dtype(bool)
    for value, original in zip(values, originals):
        np.testing.assert_equal(value, original)
    shared.assert_called_once_with(*values)


@pytest.mark.parametrize('name', ['type_change_MT', 'type_change_CE'])
def test_stellar_type_change_masks_preserve_short_post_error(name):
    from src.Utils import utils

    with pytest.raises(IndexError):
        getattr(utils, name)([0, 1], [0], [1], [1], 'unchanged')


@pytest.mark.parametrize('rows', [0, 3])
def test_shared_mask_hdus_preserve_original_fits_schema(rows):
    from io import BytesIO
    from astropy.io import fits
    from astropy.table import Table
    from src.Processing.mask_tables import build_mask_hdus

    system_names = ['MASKSPBH1', 'MASKSPBH2', 'MASKSPunb', 'MASKSPdco', 'MASKSPmrgr', 'MASKMTinSP', 'ORBITALPERIODSP']
    transfer_names = [
        'MASKPREMTBH1', 'MASKPREMTBH2', 'MASKPREMTBHNS1', 'MASKPREMTBHNS2', 'MASKPREMTBHMS1', 'MASKPREMTBHMS2',
        'MASKPREMTnonBH', 'MASKPREMTSEMAJ', 'MASKPREMTnegCE', 'MASKPREMTposCE', 'MASKFIRSTMT',
        'MASKPSTMTBH1', 'MASKPSTMTBH2', 'MASKPSTMTBHNS1', 'MASKPSTMTBHNS2', 'MASKPSTMTBHMS1', 'MASKPSTMTBHMS2',
        'MASKPSTMTnonBH', 'MASKPSTMTSEMAJ', 'MASKPSTMTnegCE', 'MASKPSTMTposCE', 'MASKLASTMT',
        'MASKTYPECHANGE1', 'MASKTYPECHANGE2', 'ORBITALPERIODPREMT', 'ORBITALPERIODPSTMT', 'MASKPREMTORBPER',
        'COSIPREMT', 'MASKPSTMTORBPER', 'COSIPSTMT', 'MASKPREMTSEARCHABILITY', 'MASKPSTMTSEARCHABILITY',
        'CEAFTERMT', 'MASKPREMTSEMAJ_masuda', 'MASKPSTMTSEMAJ_masuda', 'MASKPREMTORBPER_masuda',
        'MASKPSTMTORBPER_masuda',
    ]
    def columns(names):
        return [np.array([index, index + 1, index + 2], dtype=np.float64)[:rows]
                if 'PERIOD' in name or name.startswith('COSI') else
            np.array([index % 2, (index + 1) % 2, 1], dtype=bool)[:rows] for index, name in enumerate(names)]

    system_columns, transfer_columns = columns(system_names), columns(transfer_names)
    originals = [column.copy() for column in system_columns + transfer_columns]
    expected = (fits.BinTableHDU(Table(data=system_columns, names=system_names)),
                fits.BinTableHDU(Table(data=transfer_columns, names=transfer_names)))
    actual = build_mask_hdus(system_columns, transfer_columns)
    for result, reference in zip(actual, expected):
        assert result.columns.names == reference.columns.names
        assert result.columns.formats == reference.columns.formats
        for name in reference.columns.names:
            np.testing.assert_array_equal(result.data[name], reference.data[name])
    expected_bytes, actual_bytes = BytesIO(), BytesIO()
    fits.HDUList([fits.PrimaryHDU(), *expected]).writeto(expected_bytes)
    fits.HDUList([fits.PrimaryHDU(), *actual]).writeto(actual_bytes)
    assert actual_bytes.getvalue() == expected_bytes.getvalue()
    for value, original in zip(system_columns + transfer_columns, originals):
        np.testing.assert_array_equal(value, original)


@pytest.mark.parametrize('relative_path', ['scripts/Stage_02_create_data_masks.py', 'src/Processing/Processes.py'])
def test_mass_transfer_workflows_reuse_mask_hdus(relative_path):
    from unittest.mock import Mock
    from src.Processing.mask_tables import SYSTEM_MASK_COLUMNS, TRANSFER_MASK_COLUMNS, build_mask_hdus

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Name)
                   and node.value.func.id == 'build_mask_hdus']
    assert len(assignments) == 1
    arrays = {name: np.array([index, index + 1]) for index, name in enumerate(SYSTEM_MASK_COLUMNS + TRANSFER_MASK_COLUMNS)}
    shared = Mock(wraps=build_mask_hdus)
    namespace = dict(arrays, build_mask_hdus=shared)
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for hdu_name, names in (('SP_mask_hdu', SYSTEM_MASK_COLUMNS), ('MT_mask_hdu', TRANSFER_MASK_COLUMNS)):
        hdu = namespace[hdu_name]
        assert hdu.columns.names == list(names)
        for name in names:
            np.testing.assert_array_equal(hdu.data[name], arrays[name])
    shared.assert_called_once()


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('masked', [False, True])
@pytest.mark.parametrize('custom', [False, True])
def test_transfer_orbit_masks_preserve_inclusive_thresholds(dtype, masked, custom):
    from src.Utils.calculations import transfer_orbit_masks

    limits = (1., 50, .2, 10) if custom else (3., 70, .4, 30)
    axis_limit, period_limit, tight_axis, tight_period = limits
    axis = np.array([0., tight_axis, axis_limit, np.nextafter(dtype(axis_limit), dtype(np.inf)), np.nan], dtype=dtype)
    period = np.array([0., tight_period, period_limit, np.nextafter(dtype(period_limit), dtype(np.inf)), np.nan], dtype=dtype)
    pre_axis, post_axis, pre_period, post_period = axis.copy(), axis[::-1].copy(), period.copy(), period[::-1].copy()
    if masked:
        pre_axis = np.ma.array(pre_axis, mask=[False, True, False, False, False])
    arguments = (pre_axis, post_axis, pre_period, post_period)
    originals = [value.copy() for value in arguments]
    expected = (pre_axis <= axis_limit, post_axis <= axis_limit, pre_period <= period_limit, post_period <= period_limit,
                pre_axis <= tight_axis, post_axis <= tight_axis, pre_period <= tight_period, post_period <= tight_period)
    kwargs = {'axis_limit_au': axis_limit, 'period_limit_days': period_limit,
              'tight_axis_limit_au': tight_axis, 'tight_period_limit_days': tight_period} if custom else {}
    actual = transfer_orbit_masks(*arguments, **kwargs)
    for result, reference in zip(actual, expected):
        np.testing.assert_equal(result, reference)
        np.testing.assert_array_equal(np.ma.getmaskarray(result), np.ma.getmaskarray(reference))
        assert type(result) is type(reference) and result.dtype == reference.dtype
    for value, original in zip(arguments, originals):
        np.testing.assert_equal(value, original)


@pytest.mark.parametrize('relative_path', ['scripts/Stage_02_create_data_masks.py', 'src/Processing/Processes.py'])
def test_mass_transfer_workflows_reuse_orbit_masks(relative_path):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import transfer_orbit_masks

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'transfer_orbit_masks']
    assert len(assignments) == 1
    pre_axis = np.array([.4, 3., np.nextafter(3., np.inf), np.nan])
    post_axis = pre_axis[::-1].copy()
    pre_period = np.array([30., 70., np.nextafter(70., np.inf), np.nan])
    post_period = pre_period[::-1].copy()
    table = Table({'SEMIMAJORAXISPREMT': pre_axis, 'SEMIMAJORAXISPSTMT': post_axis})
    shared = Mock(wraps=transfer_orbit_masks)
    namespace = {'MT': table, 'ORBITALPERIODPREMT': pre_period, 'ORBITALPERIODPSTMT': post_period,
                 'calc': SimpleNamespace(transfer_orbit_masks=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    expected = (pre_axis <= 3., post_axis <= 3., pre_period <= 70, post_period <= 70,
                pre_axis <= .4, post_axis <= .4, pre_period <= 30, post_period <= 30)
    names = ('MASKPREMTSEMAJ', 'MASKPSTMTSEMAJ', 'MASKPREMTORBPER', 'MASKPSTMTORBPER',
             'MASKPREMTSEMAJ_masuda', 'MASKPSTMTSEMAJ_masuda', 'MASKPREMTORBPER_masuda', 'MASKPSTMTORBPER_masuda')
    for name, reference in zip(names, expected):
        np.testing.assert_array_equal(namespace[name], reference)
    shared.assert_called_once()


@pytest.mark.parametrize('dtype', [np.int8, np.int64, np.float64])
@pytest.mark.parametrize('masked', [False, True])
def test_single_black_hole_masks_preserve_original_definitions(dtype, masked):
    from src.Utils.calculations import single_black_hole_masks

    types = np.array([0, 1, 2, 13, 14], dtype=dtype)
    primary, secondary = np.repeat(types, types.size), np.tile(types, types.size)
    if masked:
        primary = np.ma.array(primary, mask=np.arange(primary.size) == 7)
    originals = primary.copy(), secondary.copy()
    expected = ((primary == 14) & (secondary != 14), (primary != 14) & (secondary == 14))
    actual = single_black_hole_masks(primary, secondary)
    for result, reference in zip(actual, expected):
        np.testing.assert_equal(result, reference)
        np.testing.assert_array_equal(np.ma.getmaskarray(result), np.ma.getmaskarray(reference))
        assert type(result) is type(reference) and result.dtype == reference.dtype
    np.testing.assert_equal(primary, originals[0])
    np.testing.assert_equal(secondary, originals[1])


@pytest.mark.parametrize('relative_path', ['scripts/Stage_02_create_data_masks.py', 'src/Processing/Processes.py'])
def test_mass_transfer_workflows_reuse_single_black_hole_masks(relative_path):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import single_black_hole_masks

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'single_black_hole_masks']
    assert len(assignments) == 3
    primary = np.array([0, 1, 2, 13, 14, 14])
    secondary = np.array([14, 14, 2, 14, 13, 14])
    stars = Table({'STELLARTYPESP1': primary, 'STELLARTYPESP2': secondary})
    transfers = Table({'STELLARTYPEPREMT1': primary, 'STELLARTYPEPREMT2': secondary,
                       'STELLARTYPEPSTMT1': secondary, 'STELLARTYPEPSTMT2': primary})
    shared = Mock(wraps=single_black_hole_masks)
    namespace = {'SP': stars, 'MT': transfers, 'calc': SimpleNamespace(single_black_hole_masks=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for stage, first, second in (('SP', primary, secondary), ('PREMT', primary, secondary),
                                 ('PSTMT', secondary, primary)):
        np.testing.assert_array_equal(namespace['MASK' + stage + 'BH1'], (first == 14) & (second != 14))
        np.testing.assert_array_equal(namespace['MASK' + stage + 'BH2'], (first != 14) & (second == 14))
    assert shared.call_count == 3


@pytest.mark.parametrize('dtype', [np.int8, np.int64, np.float64])
@pytest.mark.parametrize('masked', [False, True])
def test_binary_stellar_type_masks_preserve_original_definitions(dtype, masked):
    from src.Utils.calculations import binary_stellar_type_masks

    types = np.array([0, 1, 2, 13, 14], dtype=dtype)
    primary, secondary = np.repeat(types, types.size), np.tile(types, types.size)
    if masked:
        primary = np.ma.array(primary, mask=np.arange(primary.size) == 7)
    originals = primary.copy(), secondary.copy()
    expected = ((primary != 14) & (secondary != 14), (primary == 14) & (secondary == 13),
                (primary == 13) & (secondary == 14), (primary == 14) & ((secondary == 0) | (secondary == 1)),
                ((primary == 0) | (primary == 1)) & (secondary == 14))
    actual = binary_stellar_type_masks(primary, secondary)
    for result, reference in zip(actual, expected):
        np.testing.assert_equal(result, reference)
        np.testing.assert_array_equal(np.ma.getmaskarray(result), np.ma.getmaskarray(reference))
        assert type(result) is type(reference) and result.dtype == reference.dtype
    np.testing.assert_equal(primary, originals[0])
    np.testing.assert_equal(secondary, originals[1])


@pytest.mark.parametrize('relative_path', ['scripts/Stage_02_create_data_masks.py', 'src/Processing/Processes.py'])
def test_mass_transfer_workflows_reuse_stellar_type_masks(relative_path):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import binary_stellar_type_masks

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'binary_stellar_type_masks']
    assert len(assignments) == 2
    primary = np.array([0, 1, 2, 13, 14, 14])
    secondary = np.array([14, 14, 2, 14, 13, 1])
    table = Table({'STELLARTYPEPREMT1': primary, 'STELLARTYPEPREMT2': secondary,
                   'STELLARTYPEPSTMT1': secondary, 'STELLARTYPEPSTMT2': primary})
    shared = Mock(wraps=binary_stellar_type_masks)
    namespace = {'MT': table, 'calc': SimpleNamespace(binary_stellar_type_masks=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    for stage, first, second in (('PREMT', primary, secondary), ('PSTMT', secondary, primary)):
        expected = ((first != 14) & (second != 14), (first == 14) & (second == 13),
                    (first == 13) & (second == 14), (first == 14) & ((second == 0) | (second == 1)),
                    ((first == 0) | (first == 1)) & (second == 14))
        for suffix, reference in zip(('nonBH', 'BHNS1', 'BHNS2', 'BHMS1', 'BHMS2'), expected):
            np.testing.assert_array_equal(namespace['MASK' + stage + suffix], reference)
    assert shared.call_count == 2


@pytest.mark.parametrize('dtype', [np.int64, np.uint64, np.float64])
@pytest.mark.parametrize('common_envelopes', [[0, 22], [22], []])
def test_mass_transfer_ce_masks_preserve_original_selection(dtype, common_envelopes):
    from src.Utils.calculations import mass_transfer_ce_masks

    event_ids = np.array([0, 11, 11, 22, 33], dtype=dtype)
    first = np.array([True, True, False, True, False])
    last = np.array([True, False, True, True, True])
    common = np.array(common_envelopes, dtype=dtype)
    originals = [value.copy() for value in (event_ids, first, last, common)]
    expected = (np.isin(event_ids * first, common, invert=True), np.isin(event_ids * first, common),
                np.isin(event_ids * last, common, invert=True), np.isin(event_ids * last, common))
    actual = mass_transfer_ce_masks(event_ids, first, last, common)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)
        assert result.dtype == reference.dtype
    for value, original in zip((event_ids, first, last, common), originals):
        np.testing.assert_array_equal(value, original)


@pytest.mark.parametrize('relative_path', ['scripts/Stage_02_create_data_masks.py', 'src/Processing/Processes.py'])
def test_mass_transfer_workflows_reuse_shared_ce_masks(relative_path):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy.table import Table
    from src.Utils.calculations import mass_transfer_ce_masks

    source = Path(__file__).resolve().parents[1] / relative_path
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(encoding='utf-8'), filename=str(source))
    assignments = [node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                   and isinstance(node.value, ast.Call) and isinstance(node.value.func, ast.Attribute)
                   and node.value.func.attr == 'mass_transfer_ce_masks']
    assert len(assignments) == 1
    event_ids = np.array([0, 11, 11, 22])
    first = np.array([True, True, False, True])
    last = np.array([True, False, True, True])
    common = np.array([0, 22])
    shared = Mock(wraps=mass_transfer_ce_masks)
    namespace = {'MT': Table({'MTs': event_ids}), 'CE': Table({'CEs': common}),
                 'MASKFIRSTMT': first, 'MASKLASTMT': last, 'calc': SimpleNamespace(mass_transfer_ce_masks=shared)}
    exec(compile(ast.Module(body=assignments, type_ignores=[]), str(source), 'exec'), namespace)
    expected = (np.isin(event_ids * first, common, invert=True), np.isin(event_ids * first, common),
                np.isin(event_ids * last, common, invert=True), np.isin(event_ids * last, common))
    for name, reference in zip(('MASKPREMTnegCE', 'MASKPREMTposCE', 'MASKPSTMTnegCE', 'MASKPSTMTposCE'), expected):
        np.testing.assert_array_equal(namespace[name], reference)
    shared.assert_called_once()


def test_mass_transfer_masks_use_fits_columns_and_real_module_imports(tmp_path, monkeypatch):
    import sys
    from types import ModuleType
    from astropy.io import fits
    from astropy.table import Table
    from src.Processing.mask_tables import build_mask_hdus
    from src.Utils import calculations, utils

    binary_module = ModuleType('src.Systems.Populations.BinaryStarPopulation')
    binary_module.BinarySystemEvolution = object
    monkeypatch.setitem(sys.modules, binary_module.__name__, binary_module)
    process_source = Path(__file__).resolve().parents[1] / 'src' / 'Processing' / 'Processes.py'
    process_specification = importlib.util.spec_from_file_location('lux_processing_test', process_source)
    Processes = importlib.util.module_from_spec(process_specification)
    process_specification.loader.exec_module(Processes)

    source = Path(__file__).resolve().parents[1] / 'scripts' / 'Stage_02_create_data_masks.py'
    specification = importlib.util.spec_from_file_location('lux_stage02_test', source)
    stage = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(stage)
    assert stage.calc is Processes.calc is calculations
    assert stage.utils is Processes.utils is utils
    assert stage.build_mask_hdus is Processes.build_mask_hdus is build_mask_hdus

    target = tmp_path / 'events.fits'
    print(f'Writing to {target}...')
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(Table({'MTs': [0, 11, 11, 22],
                                                             'type1': [14, 13, 0, 2],
                                                             'type2': [13, 14, 14, 2],
                                                             'pre_axis': [.4, 3., 4., np.nan],
                                                             'post_axis': [3., .4, 5., np.nan]})),
                  fits.BinTableHDU(Table({'CEs': [0, 22]}))]).writeto(target)
    print(f'Reading from {target}...')
    with fits.open(target) as hdus:
        event_ids, common = hdus[1].data['MTs'], hdus[2].data['CEs']
        first = np.array([True, True, False, True])
        last = np.array([True, False, True, True])
        expected = (np.isin(event_ids * first, common, invert=True), np.isin(event_ids * first, common),
                    np.isin(event_ids * last, common, invert=True), np.isin(event_ids * last, common))
        actual = stage.calc.mass_transfer_ce_masks(event_ids, first, last, common)
        for result, reference in zip(actual, expected):
            np.testing.assert_array_equal(result, reference)
        primary, secondary = hdus[1].data['type1'], hdus[1].data['type2']
        changed_primary, changed_secondary = stage.utils.type_change_MT(primary, secondary, secondary, primary, 'test')
        np.testing.assert_array_equal(changed_primary, primary != secondary)
        np.testing.assert_array_equal(changed_secondary, secondary != primary)
        selected_changes = stage.calc.changed_component_events(changed_primary, changed_secondary)
        np.testing.assert_array_equal(selected_changes, (changed_primary == 1) | (changed_secondary == 1))
        expected_black_holes = ((primary == 14) & (secondary != 14), (primary != 14) & (secondary == 14))
        for result, reference in zip(stage.calc.single_black_hole_masks(primary, secondary), expected_black_holes):
            np.testing.assert_array_equal(result, reference)
        expected_types = ((primary != 14) & (secondary != 14), (primary == 14) & (secondary == 13),
                          (primary == 13) & (secondary == 14), (primary == 14) & ((secondary == 0) | (secondary == 1)),
                          ((primary == 0) | (primary == 1)) & (secondary == 14))
        for result, reference in zip(stage.calc.binary_stellar_type_masks(primary, secondary), expected_types):
            np.testing.assert_array_equal(result, reference)
        selected = stage.calc.main_sequence_companion_events(expected_types[3], expected_types[4], first)
        np.testing.assert_array_equal(selected, (expected_types[3] | expected_types[4]) & first)
        pre_axis, post_axis = hdus[1].data['pre_axis'], hdus[1].data['post_axis']
        pre_period, post_period = np.array([30., 70., 80., np.nan]), np.array([70., 30., 90., np.nan])
        expected_orbits = (pre_axis <= 3., post_axis <= 3., pre_period <= 70, post_period <= 70,
                           pre_axis <= .4, post_axis <= .4, pre_period <= 30, post_period <= 30)
        for result, reference in zip(stage.calc.transfer_orbit_masks(pre_axis, post_axis, pre_period, post_period), expected_orbits):
            np.testing.assert_array_equal(result, reference)


@pytest.mark.parametrize(('name', 'scale'), [('percentage', 100), ('ppm', 1e6)])
@pytest.mark.parametrize('kind', ['scalar', 'float32', 'float64', 'masked', 'quantity'])
def test_population_fraction_helpers_reuse_scale_first_arithmetic(name, scale, kind, monkeypatch):
    from astropy import units as u
    from unittest.mock import Mock
    from src.Utils import calculations
    from tdpy.statistics import scaled_fraction

    values = np.array([0., 1., 3., 10.], dtype=np.float32 if kind == 'float32' else np.float64)
    if kind == 'scalar':
        values = 3.0
    elif kind == 'masked':
        values = np.ma.array(values, mask=[False, True, False, False])
    elif kind == 'quantity':
        values = values * u.Jy
    original = values.copy() if hasattr(values, 'copy') else values
    expected = values * (scale / 7)
    assert calculations.scaled_fraction is scaled_fraction
    shared = Mock(wraps=scaled_fraction)
    monkeypatch.setattr(calculations, 'scaled_fraction', shared)
    actual = getattr(calculations, name)(7, values)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    np.testing.assert_equal(values, original)
    shared.assert_called_once_with(values, 7, scale=scale)


@pytest.mark.parametrize('name', ['percentage', 'ppm'])
def test_population_fraction_helpers_preserve_zero_size(name):
    from src.Utils import calculations

    with pytest.raises(ZeroDivisionError):
        getattr(calculations, name)(0, 1)


@pytest.mark.parametrize('count', [0, 1, 7])
def test_searchability_preserves_random_draws_and_printed_cosines(count, monkeypatch):
    from unittest.mock import Mock
    from src.Utils import calculations

    state = np.random.get_state()
    try:
        np.random.seed(123)
        angles = np.random.uniform(-np.pi, np.pi, count)
        cosines = np.absolute(np.cos(angles))
        expected = [cosines <= np.cos(np.deg2rad(89.9))][0]
        expected_next = np.random.random()
        printer = Mock()
        monkeypatch.setattr(calculations, 'print', printer, raising=False)
        np.random.seed(123)
        actual = calculations.searchability(np.arange(count))
        actual_next = np.random.random()
        np.testing.assert_array_equal(actual, expected)
        assert type(actual) is type(expected) and actual.dtype == expected.dtype
        assert actual_next == expected_next
        printer.assert_called_once()
        np.testing.assert_array_equal(printer.call_args.args[0], cosines)
    finally:
        np.random.set_state(state)


@pytest.mark.parametrize('kind', ['scalar', 'array', 'masked', 'empty'])
def test_envelope_ejection_preserves_original_comparison(kind):
    from src.Utils.calculations import envelope_ejection

    first = np.array([1., 2., np.nan], dtype=np.float32)
    second = np.array([.5, 1., 1.], dtype=np.float32)
    axis = np.array([1.5, 4., 5.], dtype=np.float32)
    if kind == 'scalar':
        first, second, axis = first[0], second[0], axis[0]
    elif kind == 'masked':
        first = np.ma.array(first, mask=[False, True, False])
    elif kind == 'empty':
        first, second, axis = first[:0], second[:0], axis[:0]
    originals = [value.copy() for value in (first, second, axis)]
    radius = np.asarray(first) + np.asarray(second)
    expected = [radius < np.asarray(axis)][0]
    actual = envelope_ejection(first, second, axis)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    for value, original in zip((first, second, axis), originals):
        np.testing.assert_equal(value, original)
        np.testing.assert_array_equal(np.ma.getmaskarray(value), np.ma.getmaskarray(original))


@pytest.mark.parametrize('kind', ['python', 'float32', 'float64', 'quantity', 'masked'])
def test_periapsis_reuses_shared_distance_without_changing_values(kind, monkeypatch):
    from unittest.mock import Mock
    from astropy import units as u
    from src.Utils import calculations
    from tdpy.dynamics import pericenter_distance

    axis, eccentricity = 2., .2
    if kind in ('float32', 'float64'):
        dtype = getattr(np, kind)
        axis = np.array([1., 2., 4.], dtype=dtype)
        eccentricity = np.array([0., .2, 1.], dtype=dtype)
    elif kind == 'quantity':
        axis = np.array([1., 2., 4.]) * u.au
    elif kind == 'masked':
        axis = np.ma.array([1., 2., 4.], mask=[False, True, False])
    assert calculations.pericenter_distance is pericenter_distance
    shared = Mock(wraps=pericenter_distance)
    monkeypatch.setattr(calculations, 'pericenter_distance', shared)
    expected = axis * (1 - eccentricity)
    actual = calculations.periapsis(axis, eccentricity)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    if kind == 'quantity':
        assert actual.unit == expected.unit
    assert shared.call_args.args[0] is axis and shared.call_args.args[1] is eccentricity
    shared.assert_called_once()


@pytest.mark.parametrize('value', [np.float32(-0.0023), np.float32(3e4), -1e-10, 0.0001, 1.0, 9.9995, 1e100])
def test_two_sig_figs_reuses_decimal_exponent(value, monkeypatch):
    from unittest.mock import Mock
    from src.Utils import plots
    from tdpy.plotting import decimal_exponent

    exponent = int(np.floor(np.log10(abs(value))))
    coefficient = round(value / 10**exponent, 1)
    expected = r'${} \times 10^{{{}}}$'.format(coefficient, exponent)
    assert plots.decimal_exponent is decimal_exponent
    shared = Mock(wraps=decimal_exponent)
    monkeypatch.setattr(plots, 'decimal_exponent', shared)
    assert plots.two_sig_figs(value) == expected
    shared.assert_called_once_with(value)
    assert plots.two_sig_figs(0) == '0'
    shared.assert_called_once_with(value)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_orbital_period_uses_separate_roots_and_original_units(dtype, scalar, monkeypatch):
    from astropy import constants, units as u
    from unittest.mock import Mock
    from src.Utils import calculations
    from tdpy.exoplanet import orbital_period_from_gravitational_parameter

    assert calculations._orbital_period_kernel is orbital_period_from_gravitational_parameter
    shared = Mock(wraps=calculations._orbital_period_kernel)
    monkeypatch.setattr(calculations, '_orbital_period_kernel', shared)
    first = np.array([1., 2.], dtype=dtype)  # [M_sun]
    second = np.array([0.5, 0.3], dtype=dtype)  # [M_sun]
    axis = np.array([0.1, 1.], dtype=dtype)  # [AU]
    originals = [values.copy() for values in (first, second, axis)]
    if scalar:
        first, second, axis = first[0], second[0], axis[0]
    first_kg = (first * constants.M_sun).to(u.kg)
    second_kg = (second * constants.M_sun).to(u.kg)
    axis_m = (axis * u.au).to(u.m)
    expected = (np.sqrt(4 * np.pi**2 * axis_m**3) / np.sqrt(constants.G * (first_kg + second_kg))).to(u.hour).value / 24
    actual = calculations.orbital_period(first, second, axis)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert shared.call_args.kwargs == {'separate_square_roots': True}
    if not scalar:
        for values, original in zip((first, second, axis), originals, strict=True):
            np.testing.assert_array_equal(values, original)


def test_orbital_period_preserves_invalid_sign_behavior():
    from src.Utils.calculations import orbital_period

    with np.errstate(invalid='ignore'):
        assert np.isnan(orbital_period(-1., -1., -1.))


def test_orbital_period_uses_tdpy():
    import subprocess
    import sys

    code = '''
import numpy as np
from astropy import constants, units as u
from src.Utils.calculations import _orbital_period_kernel, orbital_period
axis, parameter = np.float32(1e5), np.float32(1e15)
actual = _orbital_period_kernel(axis, parameter, separate_square_roots=True)
expected = np.sqrt(4 * np.pi**2 * axis**3) / np.sqrt(parameter)
assert actual == expected and type(actual) is type(expected)
axis_m = (0.1 * u.au).to(u.m)
mass_kg = (1. * constants.M_sun).to(u.kg) + (0.5 * constants.M_sun).to(u.kg)
expected_days = (np.sqrt(4 * np.pi**2 * axis_m**3) / np.sqrt(constants.G * mass_kg)).to(u.hour).value / 24
assert orbital_period(1., 0.5, 0.1) == expected_days
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('name', ['orbitalPeriodSP', 'orbitalPeriodDC'])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_historical_compas_period_preserves_constants_and_root_order(name, dtype):
    from unittest.mock import Mock
    from src.Utils.calculations import _orbital_period_kernel
    from tdpy.astro import days_per_julian_year

    source = Path(__file__).parents[1] / 'old/02_COMPAS_analysis.py'
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    imports = next(node for node in tree.body if isinstance(node, ast.ImportFrom)
                   and node.module == 'tdpy.exoplanet')
    year_import = next(node for node in tree.body if isinstance(node, ast.ImportFrom)
                       and node.module == 'tdpy.astro')
    assignment = next(node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                      and any(isinstance(target, ast.Name) and target.id == name for target in node.targets))
    axis = np.array([0.1, 0.4, 1.], dtype=dtype)  # [AU]
    mass = np.array([1., 3., 10.], dtype=dtype)  # [M_sun]
    original = axis.copy(), mass.copy()
    namespace = {'np': np, 'A': axis, 'M': mass, 'G': 39.4769264}
    exec(compile(ast.Module(body=[imports], type_ignores=[]), str(source), 'exec'), namespace)
    exec(compile(ast.Module(body=[year_import], type_ignores=[]), str(source), 'exec'), namespace)
    assert namespace['_orbital_period_kernel'] is _orbital_period_kernel
    assert namespace['days_per_julian_year'] is days_per_julian_year
    shared = Mock(wraps=_orbital_period_kernel)
    year = Mock(wraps=days_per_julian_year)
    namespace['_orbital_period_kernel'] = shared
    namespace['days_per_julian_year'] = year
    exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
    expected = (np.sqrt(4 * np.pi**2 * axis**3) / np.sqrt(39.4769264 * mass)) * 365.25
    np.testing.assert_array_equal(namespace[name], expected)
    assert namespace[name].dtype == expected.dtype
    np.testing.assert_array_equal(axis, original[0])
    np.testing.assert_array_equal(mass, original[1])
    shared.assert_called_once()
    year.assert_called_once_with()
    assert shared.call_args.kwargs == {'separate_square_roots': True}


def test_historical_compas_period_uses_tdpy():
    from tdpy.exoplanet import orbital_period_from_gravitational_parameter

    source = Path(__file__).parents[1] / 'old/02_COMPAS_analysis.py'
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    imports = next(node for node in tree.body if isinstance(node, ast.ImportFrom)
                   and node.module == 'tdpy.exoplanet')
    namespace = {'np': np}
    exec(compile(ast.Module(body=[imports], type_ignores=[]), str(source), 'exec'), namespace)
    assert namespace['_orbital_period_kernel'] is orbital_period_from_gravitational_parameter
    expected = np.sqrt(4 * np.pi**2 * 0.4**3) / np.sqrt(39.4769264 * 3.)
    assert namespace['_orbital_period_kernel'](0.4, 39.4769264 * 3., separate_square_roots=True) == expected


@pytest.mark.parametrize('verbosity', ['0', '1'])
def test_rename_runs_preserves_contents_and_uses_numeric_order(tmp_path, monkeypatch, capsys, verbosity):
    from src.Utils.utils import rename_runs

    for number in (10, 2):
        folder = tmp_path / f'COMPAS_Output_{number} (1)'
        folder.mkdir()
        (folder / 'result.txt').write_text(f'original run {number}', encoding='utf-8')
    unrelated = tmp_path / 'other_run'
    unrelated.mkdir()
    matching_file = tmp_path / 'COMPAS_Output_7 (1)'
    matching_file.write_text('not a run directory', encoding='utf-8')
    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)

    rename_runs(100, tmp_path)

    assert (tmp_path / 'COMPAS_Output_100' / 'result.txt').read_text() == 'original run 2'
    assert (tmp_path / 'COMPAS_Output_101' / 'result.txt').read_text() == 'original run 10'
    assert unrelated.is_dir()
    assert matching_file.read_text() == 'not a run directory'
    assert not (tmp_path / 'COMPAS_Output_2 (1)').exists()
    assert not (tmp_path / 'COMPAS_Output_10 (1)').exists()
    expected = (f'Reading from {tmp_path}...\n'
                f'Writing to {tmp_path / "COMPAS_Output_100"}...\n'
                f'Writing to {tmp_path / "COMPAS_Output_101"}...\n')
    assert capsys.readouterr().out == (expected if verbosity == '1' else '')


@pytest.mark.parametrize('destination_kind', ['directory', 'file', 'broken_symlink'])
def test_rename_runs_rejects_all_destination_collisions_before_moving(tmp_path, destination_kind):
    from src.Utils.utils import rename_runs

    for number in (2, 10):
        folder = tmp_path / f'COMPAS_Output_{number} (1)'
        folder.mkdir()
        (folder / 'result.txt').write_text(f'original run {number}', encoding='utf-8')
    collision = tmp_path / 'COMPAS_Output_101'
    if destination_kind == 'directory':
        collision.mkdir()
    elif destination_kind == 'file':
        collision.write_text('existing destination', encoding='utf-8')
    else:
        collision.symlink_to(tmp_path / 'absent_target')
    original_entries = {entry.name: entry.lstat().st_ino for entry in tmp_path.iterdir()}

    with pytest.raises(FileExistsError, match='COMPAS_Output_101'):
        rename_runs(100, tmp_path)

    assert {entry.name: entry.lstat().st_ino for entry in tmp_path.iterdir()} == original_entries
    for number in (2, 10):
        assert (tmp_path / f'COMPAS_Output_{number} (1)' / 'result.txt').read_text() == f'original run {number}'
    if destination_kind == 'file':
        assert collision.read_text() == 'existing destination'


@pytest.mark.parametrize("value", [0.0, -0.012, 1.234, 9876.0])
def test_one_significant_figure_formatter_matches_python_format(value):
    from src.Utils import plots

    assert plots.format_to_1sf(value, 0) == f"{value:.1g}"


def test_kroupa_analysis_import_does_not_run_plots_or_print(capsys, monkeypatch):
    import matplotlib.pyplot as plt

    source = Path(__file__).parents[1] / 'scripts' / 'kroupa_dist_test.py'
    spec = importlib.util.spec_from_file_location('kroupa_import_check', source)
    module = importlib.util.module_from_spec(spec)
    with plt.rc_context():
        original_size = plt.rcParams['savefig.dpi']
        monkeypatch.setattr(plt, 'figure', lambda *args, **kwargs: pytest.fail('Analysis plotted during import'))
        spec.loader.exec_module(module)
        assert plt.rcParams['savefig.dpi'] == original_size
    assert capsys.readouterr().out == ''
    assert callable(module.main)
    assert module.kroupa_pdf(10.0) > 0


@pytest.mark.parametrize('dtype', [float, np.float32, np.float64])
@pytest.mark.parametrize('mass', [0.01, np.nextafter(0.08, 0.), 0.08,
                                 np.nextafter(0.08, 1.), np.nextafter(0.5, 0.), 0.5, 5., 150.])
def test_kroupa_piecewise_function_is_shared_and_preserves_values(dtype, mass):
    from src.Utils import calculations
    from src.Utils.initial_mass_function import kroupa_imf_continuous

    value = dtype(mass)
    expected = value**(-0.3) if value <= 0.08 else value**(-1.3) if value < 0.5 else value**(-2.3)
    assert calculations.kroupa_imf_continuous is kroupa_imf_continuous
    actual = kroupa_imf_continuous(value)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)


def test_kroupa_script_reuses_piecewise_function_and_preserves_normalization(monkeypatch):
    import matplotlib as mpl
    from scipy.integrate import quad
    from unittest.mock import Mock
    from src.Utils import calculations
    from src.Utils import initial_mass_function
    from src.Utils.initial_mass_function import kroupa_imf_continuous, kroupa_imf_normalization

    source = Path(__file__).parents[1] / 'scripts' / 'kroupa_dist_test.py'
    specification = importlib.util.spec_from_file_location('kroupa_shared_check', source)
    module = importlib.util.module_from_spec(specification)
    shared = Mock(wraps=kroupa_imf_normalization)
    monkeypatch.setattr(initial_mass_function, 'kroupa_imf_normalization', shared)
    specification.loader.exec_module(module)
    shared.assert_called_once_with(5, 150)
    assert module.kroupa_imf_continuous is calculations.kroupa_imf_continuous is kroupa_imf_continuous
    assert module.n_lines == 10
    np.testing.assert_array_equal(module.colors, mpl.colormaps['plasma'](np.linspace(0, 1, 10)))
    normalization = quad(lambda mass: mass**(-2.3), 5, 150)[0]
    assert module.normalization == normalization
    for mass in (5., 12., 25., 60., 150.):
        assert module.kroupa_pdf(mass) == mass**(-2.3) / normalization
    masses = np.linspace(5, 150, 1000)
    expected = np.array([mass**(-2.3) for mass in masses]) / normalization
    monkeypatch.setattr(calculations, 'kroupa_imf_normalization', shared)
    np.testing.assert_array_equal(calculations.kroupa_imf_normalized(5, 150), expected)
    assert shared.call_count == 2
    assert shared.call_args.args == (5, 150)


@pytest.mark.parametrize(('lower', 'upper'), [(0.01, 0.07), (0.1, 0.4), (0.5, 150.),
                                               (0.01, 2.), (150., 5.), (5., 5.)])
def test_kroupa_shared_normalization_preserves_integration(lower, upper, monkeypatch):
    import warnings
    from scipy.integrate import quad
    from unittest.mock import Mock
    from src.Utils import initial_mass_function

    with warnings.catch_warnings(record=True) as expected_warnings:
        warnings.simplefilter('always')
        expected = quad(initial_mass_function.kroupa_imf_continuous, lower, upper)[0]
    shared = Mock(wraps=quad)
    monkeypatch.setattr(initial_mass_function, 'quad', shared)
    with warnings.catch_warnings(record=True) as actual_warnings:
        warnings.simplefilter('always')
        actual = initial_mass_function.kroupa_imf_normalization(lower, upper)

    assert actual == expected
    assert type(actual) is type(expected)
    assert [(item.category, str(item.message)) for item in actual_warnings] == [
        (item.category, str(item.message)) for item in expected_warnings]
    shared.assert_called_once_with(initial_mass_function.kroupa_imf_continuous, lower, upper)


def test_kroupa_script_import_does_not_require_tdpy(tmp_path):
    import os
    import subprocess
    import sys

    source = Path(__file__).parents[1] / 'scripts' / 'kroupa_dist_test.py'
    code = ('import runpy, sys; sys.modules["tdpy"] = None; '
            'namespace = runpy.run_path(sys.argv[1]); '
            'assert namespace["kroupa_pdf"](10.0) > 0')
    environment = os.environ.copy()
    environment.pop('PYTHONPATH', None)
    result = subprocess.run([sys.executable, '-c', code, str(source)], cwd=tmp_path,
                            env=environment, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ''
    assert not list(tmp_path.iterdir())


def test_kroupa_analysis_labels_match_integrated_bounds(tmp_path, monkeypatch, capsys):
    import matplotlib.pyplot as plt
    from scipy.integrate import quad

    source = Path(__file__).parents[1] / 'scripts' / 'kroupa_dist_test.py'
    specification = importlib.util.spec_from_file_location('kroupa_bounds_check', source)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    figures = []
    monkeypatch.setattr(plt, 'savefig', lambda *args, **kwargs: figures.append(plt.gcf()))
    with plt.rc_context():
        module.main(tmp_path)
    output = capsys.readouterr().out

    assert len(figures) == 2
    axis = figures[0].axes[0]
    labels = [text.get_text() for text in axis.get_legend().get_texts()]
    assert r'(12-150)M$_{\odot}$' in labels
    expected_fraction = quad(lambda mass: mass**-2.3, 12, 150)[0] / quad(
        lambda mass: mass**-2.3, 5, 150)[0]
    assert fr'$\Delta$(12-150)M$_\odot$ = $\sim${expected_fraction*100:.0f}%' in [
        text.get_text() for text in axis.texts]
    shaded_masses = axis.collections[1].get_paths()[0].vertices[:, 0]
    assert 12. <= shaded_masses.min() < 12.1
    assert 149. <= shaded_masses.max() <= 150.
    assert any('12-150' in text.get_text() for text in figures[1].axes[0].texts)
    assert 'For interval $[12,150]$ M☉' in output
    assert '20-150' not in output
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('x_labels', [None, ['First time [Myr]', 'Second time [Myr]']])
@pytest.mark.parametrize('panel_count', [1, 2])
def test_time_evolution_labels_axes_without_changing_series(x_labels, panel_count, tmp_path, monkeypatch):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from src.Utils import plots

    times = np.array([0.0, 1.0, 2.0])  # [Myr]
    series = [np.array([1.0, 2.0, 3.0]), np.array([4.0, 3.0, 2.0])][:panel_count]
    original_times = times.copy()
    original_series = [values.copy() for values in series]
    figures = []
    monkeypatch.setattr(plots.plt, 'savefig', lambda *args, **kwargs: figures.append(plots.plt.gcf()))

    plots.plot_time_evolution(
        [times], [[values] for values in series], ['First quantity', 'Second quantity'][:panel_count],
        ['Model'], str(tmp_path), x_labels=None if x_labels is None else x_labels[:panel_count],
    )

    figure = figures[0]
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    if x_labels is None:
        assert figure._supxlabel.get_text() == 'Time [Myr]'
    else:
        assert [axis.get_xlabel() for axis in figure.axes] == x_labels[:panel_count]
    for axis, expected in zip(figure.axes, original_series):
        np.testing.assert_array_equal(axis.lines[0].get_xdata(), original_times)
        np.testing.assert_array_equal(axis.lines[0].get_ydata(), expected)
    np.testing.assert_array_equal(times, original_times)
    for actual, expected in zip(series, original_series):
        np.testing.assert_array_equal(actual, expected)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize('rows,cols', [(1, 1), (1, 2), (2, 1), (2, 2)])
@pytest.mark.parametrize('label_axes', [False, True])
def test_property_histograms_support_all_subplot_shapes(rows, cols, label_axes, tmp_path, monkeypatch):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from src.Utils import plots

    samples = [np.linspace(0.2, 1.2, 41) + 0.1 * index for index in range(rows * cols)]
    originals = [values.copy() for values in samples]
    labels = [f'Population {index + 1}' for index in range(rows * cols)]
    x_labels = [f'Mass parameter {index + 1} [M_sun]' for index in range(rows * cols)] if label_axes else None
    y_labels = [f'Population {index + 1} count' for index in range(rows * cols)] if label_axes else None
    figures = []
    monkeypatch.setattr(plots.plt, 'savefig', lambda *args, **kwargs: figures.append(plots.plt.gcf()))

    plots.plot_bhms_properties_histogram(
        rows, cols, samples, samples, y_labels, labels, str(tmp_path) + '/',
        x_labels=x_labels,
    )

    figure = figures[0]
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    assert len(figure.axes) == rows * cols
    for index, (axis, original, label) in enumerate(zip(figure.axes, originals, labels)):
        heights, edges = np.histogram(original, bins=20)
        np.testing.assert_array_equal([rectangle.get_height() for rectangle in axis.patches], heights)
        np.testing.assert_allclose([rectangle.get_x() for rectangle in axis.patches], edges[:-1])
        np.testing.assert_allclose([rectangle.get_width() for rectangle in axis.patches], np.diff(edges))
        assert axis.get_title() == label
        assert axis.get_xlabel() == (x_labels[index] if label_axes else '')
        assert axis.get_ylabel() == (y_labels[index] if label_axes else '')
    for actual, original in zip(samples, originals):
        np.testing.assert_array_equal(actual, original)
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize(
    ('first', 'second', 'expected_first', 'expected_second'),
    [
        ([1.0, 10.0, 100.0], [1.0, -1.0, 100.0], [0.0, 2.0], [0.0, 2.0]),
        ([1.0, 10.0, 100.0, -1.0, 10000.0], [-1.0, 10.0, 100.0, 1000.0, 100000.0], [1.0, 2.0, 4.0], [1.0, 2.0, 5.0]),
        ([0.0, np.nan, np.inf, 10.0, -1.0], [1.0, 2.0, 3.0, 100.0, 4.0], [1.0], [2.0]),
        ([0.0, -1.0, np.nan], [1.0, 2.0, 3.0], [], []),
        ([], [], [], []),
    ],
)
def test_mylog_filters_pairs_jointly_without_domain_warnings(first, second, expected_first, expected_second):
    with np.errstate(divide='raise', invalid='raise'):
        actual_first, actual_second = mylog(first, second)
    np.testing.assert_array_equal(actual_first, expected_first)
    np.testing.assert_array_equal(actual_second, expected_second)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_mylog_preserves_all_positive_values_and_input_arrays(dtype):
    first = np.array([0.1, 1.0, 2.0, 10.0, 100.0], dtype=dtype)
    second = np.array([0.01, 0.2, 3.0, 100.0, 1000.0], dtype=dtype)
    original_first, original_second = first.copy(), second.copy()

    actual_first, actual_second = mylog(first, second)

    np.testing.assert_array_equal(actual_first, np.log10(first))
    np.testing.assert_array_equal(actual_second, np.log10(second))
    assert actual_first.dtype == first.dtype
    assert actual_second.dtype == second.dtype
    np.testing.assert_array_equal(first, original_first)
    np.testing.assert_array_equal(second, original_second)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('masked', [False, True])
def test_mylog_reuses_finite_pair_mask_without_changing_selection(dtype, masked, monkeypatch):
    from unittest.mock import Mock
    import src.Utils.calculations as calculations
    from tdpy.statistics import finite_pair_mask

    first = np.array([1., 2., -1., np.nan, 4., np.inf, 100.], dtype=dtype)
    second = np.array([10., 20., 30., 40., np.inf, 50., 1000.], dtype=dtype)
    if masked:
        first = np.ma.array(first, mask=[False, True, False, False, False, False, False])
        second = np.ma.array(second, mask=[False, False, False, False, False, False, True])
    originals = first.copy(), second.copy()
    monkeypatch.setattr(calculations, 'finite_pair_mask',
                        lambda first, second: np.isfinite(first) & np.isfinite(second))
    with np.errstate(divide='raise', invalid='raise'):
        expected = calculations.mylog(first, second)
    shared = Mock(wraps=finite_pair_mask)
    monkeypatch.setattr(calculations, 'finite_pair_mask', shared)
    with np.errstate(divide='raise', invalid='raise'):
        actual = calculations.mylog(first, second)

    for current, previous in zip(actual, expected, strict=True):
        np.testing.assert_array_equal(current, previous)
        assert current.dtype == previous.dtype
    shared.assert_called_once()
    np.testing.assert_equal(shared.call_args.args[0], np.ma.asarray(first).data)
    np.testing.assert_equal(shared.call_args.args[1], np.ma.asarray(second).data)
    np.testing.assert_equal(first, originals[0])
    np.testing.assert_equal(second, originals[1])


def test_mylog_respects_masks_in_both_inputs():
    first = np.ma.array([1.0, 10.0, 100.0], mask=[False, True, False])
    second = np.ma.array([10.0, 100.0, 1000.0], mask=[True, False, False])

    actual_first, actual_second = mylog(first, second)

    np.testing.assert_array_equal(actual_first, [2.0])
    np.testing.assert_array_equal(actual_second, [3.0])


def test_mylog_handles_matching_dataframe_column_positions():
    frame = pd.DataFrame({'first': [1.0, 10.0, 100.0], 'second': [10.0, -1.0, 1000.0]}, index=[8, 3, 5])
    actual_first, actual_second = mylog(frame['first'], frame['second'])
    np.testing.assert_array_equal(actual_first, [0.0, 2.0])
    np.testing.assert_array_equal(actual_second, [1.0, 3.0])


def test_mylog_rejects_shapes_that_would_broadcast_unpaired_observations():
    with pytest.raises(ValueError, match='same shape'):
        mylog(np.ones((3, 1)), np.ones(3))


@pytest.mark.parametrize('filename', ['Stage_03a_original.py', 'Stage_03b_original.py', 'Stage_03b.py'])
def test_plotting_scripts_use_the_shared_calculations_without_starting_pipelines(filename):
    path = Path(__file__).parents[1] / 'scripts' / filename
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    assert not any(isinstance(node, ast.FunctionDef) and node.name in {'mylog', 'percentage'} for node in tree.body)
    imports = [
        node for node in tree.body
        if isinstance(node, ast.ImportFrom) and node.module in {'src.Utils', 'src.Utils.calculations'}
    ]
    namespace = {}

    exec(compile(ast.Module(body=imports, type_ignores=[]), str(path), 'exec'), namespace)

    assert namespace['mylog'] is mylog
    assert namespace['percentage'] is namespace['calc'].percentage
    first, second = namespace['mylog']([1.0, 10.0, 100.0], [1.0, -1.0, 100.0])
    np.testing.assert_array_equal(first, [0.0, 2.0])
    np.testing.assert_array_equal(second, [0.0, 2.0])
    np.testing.assert_array_equal(namespace['percentage'](4, np.array([1, 2])), [25.0, 50.0])
