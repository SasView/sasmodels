"""
Write the parameter name categories to guide/parameter_names.inc, which is
included in the plugin model guide.
"""

import sys

sys.path.append('..')

from sasmodels.parameter_categories import make_rst  # noqa: E402

with open('guide/parameter_names.inc', 'w', encoding='utf-8') as fid:
    fid.write(make_rst())
