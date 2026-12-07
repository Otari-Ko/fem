import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from reference import project_reference


class ReferenceTest(unittest.TestCase):
    def test_questions_find_the_relevant_section_first(self):
        examples = (
            ('Наложить две кривые реакции по времени из разных прогонов в интерфейсе', 'workbench'),
            ('Как сгустить сетку около отверстий?', 'meshing'),
            ('Как задать переменное давление и несовместимые ГУ?', 'case_setup'),
            ('What does orientation row names a group it does not own mean?', 'troubleshooting'),
            ('How do I overlay curves from two runs?', 'workbench'),
        )
        for query, topic in examples:
            with self.subTest(query=query):
                matches = project_reference(query=query)['matches']
                self.assertEqual(matches[0]['topic'], topic)
                self.assertLessEqual(len(matches), 3)

    def test_index_points_to_readable_sections(self):
        topics = project_reference('index')['topics']
        self.assertIn('crystal_plasticity', {topic['topic'] for topic in topics})
        for topic in topics:
            section = project_reference(topic['topic'])
            self.assertEqual(section['source'], topic['source'])
            self.assertTrue(section['markdown'])
            self.assertNotIn('<!-- search:', section['markdown'])

    def test_unrelated_question_returns_the_index(self):
        result = project_reference(query='How much is a subscription to Spotify?')
        self.assertEqual(result['matches'], [])
        self.assertTrue(result['topics'])


if __name__ == '__main__':
    unittest.main()
