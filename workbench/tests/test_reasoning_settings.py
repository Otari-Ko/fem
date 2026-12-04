from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
import project
from server import Service


class ReasoningSettingsTest(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        config = Path(scratch.name)
        overrides = patch.multiple(project, CONFIG=config, SETTINGS_FILE=config / 'settings.json',
                                   ZAI_KEY_FILE=config / 'unused-key.json')
        overrides.start()
        self.addCleanup(overrides.stop)
        self.service = Service('desktop')
        self.addCleanup(self.service.server_close)

    def settings(self, **changes):
        if changes:
            return self.service.dispatch('save_settings', {'settings': changes}, self.service.token)
        return self.service.dispatch('settings', {}, self.service.token)

    def test_existing_profiles_get_low_and_supported_models_offer_all_levels(self):
        project.write_json(project.SETTINGS_FILE, {'model': 'glm-5.3-flash'})
        settings = self.settings()
        self.assertEqual(settings['reasoning_effort'], 'low')
        models = {row['id']: row['reasoning_efforts'] for row in settings['models']}
        for model in ('glm-5.3', 'glm-5.3-flash', 'glm-5.3-flashx'):
            self.assertEqual(models[model], ['low', 'high', 'max'])
        self.assertEqual(models['glm-4.5-flash'], [])
        self.assertEqual(models['glm-4.7-flash'], [])

    def test_selection_persists_on_reopen_and_survives_model_changes(self):
        selected = self.settings(model='glm-5.3-flash', reasoning_effort='max')
        self.assertEqual(selected['reasoning_effort'], 'max')
        self.settings(model='glm-4.5-flash')
        self.assertEqual(self.settings(model='glm-5.3')['reasoning_effort'], 'max')
        self.assertEqual(self.settings()['reasoning_effort'], 'max')
        with self.assertRaises(ValueError):
            self.settings(reasoning_effort=['high'])
        self.assertEqual(self.settings()['reasoning_effort'], 'max')


if __name__ == '__main__':
    unittest.main()
