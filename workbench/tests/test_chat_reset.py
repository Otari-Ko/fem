# /// script
# requires-python = ">=3.11"
# dependencies = ["mcp==2.3.0", "gmsh==4.15.2", "numpy==2.4.3", "pyyaml==6.0.3"]
# ///

import asyncio
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'backend'))
from agent import ACTIVE, TURNS, ChatTurn, append_chat, prompt_with_recent_requests, read_chat, send_chat
from project import create_project
from server import Service


class ChatResetTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.project = create_project(scratch.name, 'chat')
        self.service = Service('desktop-token')
        self.addCleanup(self.service.server_close)
        self.args = {'project': str(self.project)}
        append_chat(self.project, {'kind': 'user', 'text': 'Old prompt'})
        append_chat(self.project, {'kind': 'session', 'text': 'old-session'}, 'old-session', 'old-toolset')

    def test_reset_archives_history_and_starts_without_the_old_context(self):
        old_history = (self.project / 'chat.json').read_bytes()
        old_case = (self.project / 'project.json').read_bytes()
        with self.assertRaises(PermissionError):
            self.service.dispatch('reset_chat', self.args, self.service.agent_token(self.project))

        self.service.dispatch('reset_chat', self.args, self.service.token)
        self.service.dispatch('reset_chat', self.args, self.service.token)
        archived, = (self.project / 'chat-history').glob('*.json')
        self.assertEqual(archived.read_bytes(), old_history)
        self.assertEqual((self.project / 'project.json').read_bytes(), old_case)
        history = read_chat(self.project)
        self.assertEqual(history, {'items': [], 'session': None, 'active': False})
        self.assertEqual(prompt_with_recent_requests('New prompt', history['items']), 'New prompt')

    def test_cannot_reset_during_an_active_reply(self):
        ACTIVE.add(self.project)
        self.addCleanup(ACTIVE.discard, self.project)
        with self.assertRaises(ValueError):
            self.service.dispatch('reset_chat', self.args, self.service.token)
        self.assertEqual(read_chat(self.project)['session'], 'old-session')
        self.assertFalse((self.project / 'chat-history').exists())

    def test_chat_rejects_repeated_failures_but_accepts_corrected_arguments_or_a_new_turn(self):
        token = self.service.agent_token(self.project)
        TURNS[self.project] = ChatTurn()
        self.addCleanup(TURNS.pop, self.project, None)
        args = {**self.args, 'revision': 0, 'conditions': []}
        with self.assertRaisesRegex(ValueError, 'сетку|mesh'):
            self.service.dispatch('apply_boundary_conditions', args, token)
        self.assertEqual(self.service.dispatch('inspect_case', self.args, token)['revision'], 0)
        with self.assertRaisesRegex(ValueError, 'изменилась|changed'):
            self.service.dispatch('apply_boundary_conditions', {**args, 'revision': 9}, token)
        with self.assertRaisesRegex(ValueError, 'сетку|mesh'):
            self.service.dispatch('apply_boundary_conditions', args, token)
        with self.assertRaisesRegex(ValueError, 'дважды|twice'):
            self.service.dispatch('apply_boundary_conditions', args, token)
        with self.assertRaisesRegex(ValueError, 'дважды|twice'):
            self.service.dispatch('inspect_case', self.args, token)
        TURNS[self.project] = ChatTurn()
        self.assertEqual(self.service.dispatch('inspect_case', self.args, token)['revision'], 0)

    def test_wait_without_id_only_uses_the_run_from_this_turn(self):
        token = self.service.agent_token(self.project)
        TURNS[self.project] = ChatTurn()
        self.addCleanup(TURNS.pop, self.project, None)
        current, archived = 'a' * 32, 'b' * 32
        with patch('server.start_run', return_value={'run_id': current}), patch('server.run_status') as status:
            with self.assertRaisesRegex(ValueError, 'run_id'):
                self.service.dispatch('run_status', self.args, token)
            self.service.dispatch('start_run', self.args, token)
            self.service.dispatch('run_status', self.args, token)
            status.assert_called_with(self.project, current)
            self.service.dispatch('run_status', {**self.args, 'run_id': archived}, token)
            status.assert_called_with(self.project, archived)
            TURNS[self.project] = ChatTurn()
            with self.assertRaisesRegex(ValueError, 'run_id'):
                self.service.dispatch('run_status', self.args, token)

    def test_timeout_preserves_partial_chat_and_allows_next_turn(self):
        script = self.project / 'fake-dsh'
        script.write_text(f'#!{sys.executable}\n' + '''
import json
from pathlib import Path
import sys

for line in sys.stdin:
    request = json.loads(line)
    if request['method'] == 'session/prompt':
        event = {'type': 'assistant/message',
                 'data': {'message': {'content': [{'type': 'text', 'text': 'Progress received'}]}}}
        print(json.dumps({'method': 'session.event', 'params': {'event': event}}), flush=True)
    if request['method'] == 'session/wait' and not Path('timeout-done').exists():
        Path('timeout-done').touch()
        continue
    print(json.dumps({'id': request['id'], 'result': {}}), flush=True)
    if request['method'] == 'shutdown':
        break
''')
        script.chmod(0o700)
        original_timeout = asyncio.timeout_at

        def shorten_session_wait(deadline):
            now = asyncio.get_running_loop().time()
            return original_timeout(now + 0.1 if deadline - now > 100 else deadline)

        def finish():
            end = time.monotonic() + 8
            while read_chat(self.project)['active'] and time.monotonic() < end:
                time.sleep(0.02)
            self.assertFalse(read_chat(self.project)['active'])
            return read_chat(self.project)['items']

        initial = (self.project / 'project.json').read_bytes()
        with patch('agent.load_settings', return_value={'dsh': str(script), 'model': 'glm-5.3-flash'}):
            with patch('agent.asyncio.timeout_at', side_effect=shorten_session_wait):
                send_chat(self.project, 'First request', '', 'test-key', self.service.endpoint, 'test-agent')
                first = finish()
            self.assertEqual(first[-2]['kind'], 'session')
            self.assertIn('Progress received', [item['text'] for item in first])
            self.assertEqual(first[-1]['kind'], 'error')
            self.assertIn('session/wait', first[-1]['text'])
            send_chat(self.project, 'Retry after timeout', '', 'test-key', self.service.endpoint, 'test-agent')
            second = finish()
        self.assertEqual([item['kind'] for item in second[len(first):]], ['user', 'assistant', 'session'])
        self.assertEqual((self.project / 'project.json').read_bytes(), initial)


if __name__ == '__main__':
    unittest.main()
