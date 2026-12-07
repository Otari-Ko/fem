"""Keep the interface language local to each request and agent turn."""

from contextlib import contextmanager
from contextvars import ContextVar


_current_language = ContextVar('interface_language', default='ru')


@contextmanager
def using_language(language: str):
    token = _current_language.set(language)
    try:
        yield
    finally:
        _current_language.reset(token)


def tr(russian: str, english: str) -> str:
    return english if _current_language.get() == 'en' else russian
