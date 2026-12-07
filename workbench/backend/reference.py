"""Read-only search of the reference shipped with this Workbench build."""

from functools import lru_cache
from pathlib import Path
import re

from locale_messages import tr


REFERENCE = Path(__file__).resolve().parents[1] / 'docs' / 'fem-project-reference.md'
SOURCE = 'docs/fem-project-reference.md'
TOKEN = re.compile(r'[a-zа-я0-9]+(?:_[a-z0-9]+)*')
STOP_WORDS = set(
    'как что где когда почему зачем про чем это наш нашем у мы в во на для по и или '
    'можно может умеет есть ли какой какие какая нужно работает использует '
    'fem workbench software solver the how what where when does can with for and or of is to in about this'.split()
)


def _terms(text: str) -> set[str]:
    words = set(TOKEN.findall(text.casefold().replace('ё', 'е'))) - STOP_WORDS
    return {word[:4] if len(word) > 4 and 'а' <= word[0] <= 'я' else word
            for word in words if len(word) > 1}


@lru_cache(maxsize=1)
def _sections(stamp: int) -> list:
    entries = []
    for section in REFERENCE.read_text(encoding='utf-8').split('\n## ')[1:]:
        title, _, body = section.partition('\n')
        heading, _, anchor = title.rpartition(' {#')
        if not heading or not anchor.endswith('}'):
            continue
        topic = anchor[:-1]
        body = body.lstrip()
        keywords = ''
        if body.startswith('<!-- search: '):
            comment, _, body = body.partition('\n')
            keywords = comment.removeprefix('<!-- search: ').removesuffix(' -->')
        entry = {'title': heading, 'topic': topic, 'source': f'{SOURCE}#{topic}'}
        entries.append((entry, body.strip(), _terms(heading + ' ' + keywords), _terms(body)))
    if not entries:
        raise RuntimeError(tr('Справочник в поставке пуст.', 'The packaged reference is empty.'))
    return entries


def project_reference(topic: str = 'overview', query: str = '') -> dict:
    if not isinstance(query, str) or len(query) > 400:
        raise ValueError(tr('Вопрос для поиска должен содержать не более 400 символов.',
                            'A reference search question must contain at most 400 characters.'))
    try:
        sections = _sections(REFERENCE.stat().st_mtime_ns)
    except OSError as error:
        raise RuntimeError(tr('Файл справочника отсутствует в поставке.',
                              'The packaged reference file is missing.')) from error
    index = [entry for entry, _, _, _ in sections]
    if query.strip():
        terms = _terms(query)
        matches = []
        for entry, body, keywords, content in sections:
            score = 4 * len(terms & keywords) + len(terms & content)
            if score:
                matches.append((score, {**entry, 'markdown': body}))
        matches.sort(key=lambda match: match[0], reverse=True)
        if matches:
            # Keep the best section and any close matches for cross-topic questions.
            return {'query': query, 'matches': [entry for score, entry in matches[:3] if 2 * score >= matches[0][0]]}
        return {'query': query, 'matches': [], 'topics': index}
    if topic == 'index':
        return {'topics': index}
    for entry, body, _, _ in sections:
        if entry['topic'] == topic:
            return {**entry, 'markdown': body}
    raise ValueError(tr('Неизвестный раздел справочника.', 'Unknown reference section.'))
