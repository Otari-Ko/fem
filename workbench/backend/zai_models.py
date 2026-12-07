"""Z.AI models offered by the Workbench Open Platform connection."""

DEFAULT_MODEL = 'glm-4.5-flash'
DEFAULT_REASONING_EFFORT = 'low'
REASONING_OUTPUT_TOKENS = {'low': 4096, 'high': 16_384, 'max': 65_536}

MODELS = {
    'glm-4.5-flash': {
        'label': 'GLM-4.5-Flash', 'billing': 'free', 'context_window': 128_000,
        'reasoning_required': False,
    },
    'glm-4.7-flash': {
        'label': 'GLM-4.7-Flash', 'billing': 'free', 'context_window': 200_000,
        'reasoning_required': False,
    },
    'glm-5.3': {
        'label': 'GLM-5.3', 'billing': 'paid', 'context_window': 1_000_000,
        'reasoning_required': True,
    },
    'glm-5.3-flash': {
        'label': 'GLM-5.3-Flash', 'billing': 'paid', 'context_window': 1_000_000,
        'reasoning_required': True,
    },
    'glm-5.3-flashx': {
        'label': 'GLM-5.3-FlashX', 'billing': 'paid', 'context_window': 1_000_000,
        'reasoning_required': True,
    },
}
