"""
Test HYDRAD simulation setup
"""
import astropy.units as u
import pathlib
import pytest

from pydrad.configure.data import get_defaults


@pytest.mark.parametrize(
    'filename',
    ['Initial_Conditions.exe',
     'HYDRAD.exe',
     pathlib.Path('Initial_Conditions') / 'profiles' / 'initial.amr',
     pathlib.Path('Initial_Conditions') / 'profiles' / 'initial.amr.gravity',
     pathlib.Path('Initial_Conditions') / 'profiles' / 'initial.amr.phy',
     pathlib.Path('Initial_Conditions') / 'profiles' / 'initial.amr.sol'])
def test_generated_files_exist(hydrad, filename):
    generated_file = pathlib.Path(hydrad / filename)
    assert generated_file.is_file()

def test_default_config():
    default_config = get_defaults()
    assert default_config['radiation']['abundance_dataset'] == 'asplund'
    assert not default_config['initial_conditions']['isothermal']
    assert default_config['general']['write_file_physical']


@pytest.mark.parametrize(('section', 'key', 'expected'), [
    ('solver', 'maximum_refinement_level', 'grid'),
    ('grid', 'safety_radiation', 'solver'),
    ('solver', 'use_openmp', 'general'),
])
def test_misplaced_option(configuration, section, key, expected):
    configuration.config[section][key] = 1
    with pytest.warns(UserWarning, match=rf'{section}\.{key}.*{expected}\.{key}'):
        configuration.validate()
    assert configuration.config[section][key] == 1


def test_custom_options(configuration):
    configuration.config['general']['my_new_param'] = 100
    configuration.config['general']['use_openmp'] = False
    configuration.config['metadata'] = {'description': 'custom run'}
    configuration.validate()


@pytest.mark.parametrize('empty', [True, False])
def test_undefined_losses(configuration, empty):
    radiation = configuration.config['radiation']
    radiation['use_power_law_radiative_losses'] = False
    for key in ('elements_nonequilibrium', 'elements_equilibrium'):
        if empty:
            radiation[key] = []
        else:
            del radiation[key]
    with pytest.warns(UserWarning, match='radiative losses'):
        configuration.validate()


@pytest.mark.parametrize('source', ['elements_equilibrium', 'elements_nonequilibrium',
                                    'use_power_law_radiative_losses'])
def test_defined_losses(configuration, source):
    radiation = configuration.config['radiation']
    radiation['use_power_law_radiative_losses'] = source == 'use_power_law_radiative_losses'
    for key in ('elements_nonequilibrium', 'elements_equilibrium'):
        radiation[key] = ['iron'] if source == key else []
    configuration.validate()


@pytest.mark.parametrize(('compile_hydrad', 'run_initial_conditions'), [(True, False), (False, False), (False, True)])
def test_setup_compilation(configuration, tmp_path, monkeypatch, compile_hydrad, run_initial_conditions):
    base = tmp_path / 'base'
    for folder in ['Initial_Conditions/build_scripts', 'Initial_Conditions/config', 'Initial_Conditions/source',
                   'HYDRAD/build_scripts', 'HYDRAD/config', 'HYDRAD/source',
                   'Radiation_Model/config', 'Radiation_Model/source',
                   'Heating_Model/config', 'Heating_Model/source']:
        (base / folder).mkdir(parents=True)
    commands = []
    monkeypatch.setattr('pydrad.configure.configure.run_shell_command', commands.append)
    configuration.config['heating']['background'] = {
        'rate': 1e-5 * u.erg / (u.cm**3 * u.s),
        'location': 45 * u.Mm,
        'scale_height': 100 * u.Mm,
    }
    output = tmp_path / 'run'
    configuration.setup_simulation(output, base,
                                   run_initial_conditions=run_initial_conditions,
                                   compile_hydrad=compile_hydrad)
    script = pathlib.Path('HYDRAD/build_scripts/build_script.bat')
    expected = ['build_script.bat', 'Initial_Conditions.exe'] if run_initial_conditions else []
    if compile_hydrad:
        expected.append(script.name)
    assert [path.name for path in commands] == expected
    assert (output / script).read_text() == configuration.hydrad_build_script
    assert (output / 'HYDRAD/source/config.h').read_text() == configuration.hydrad_header
    assert (output / 'pydrad_config.asdf').is_file()
    assert (output / 'Results').is_dir()


def test_setup_validates_before_copying(configuration, tmp_path):
    configuration.config['solver']['adapt_every_n_time_steps'] = 1
    configuration.config['radiation']['use_power_law_radiative_losses'] = False
    configuration.config['radiation']['elements_nonequilibrium'] = []
    with (
        pytest.warns(UserWarning, match='adapt_every_n_time_steps|radiative losses') as recorded,
        pytest.raises(FileNotFoundError),
    ):
        configuration.setup_simulation(tmp_path / 'output', tmp_path / 'missing')
    assert any('grid.adapt_every_n_time_steps' in str(w.message) for w in recorded)
    assert any('radiative losses' in str(w.message) for w in recorded)
