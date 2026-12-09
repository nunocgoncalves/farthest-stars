"""Where things live. Every script runs with the current directory set to OUT (run.sh does this)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)                       # the repository; the site is in public/
CAT = os.path.join(HERE, 'cat')                    # downloaded catalogues (./run.sh fetch), not committed
OUT = os.path.join(HERE, 'out')                    # every generated file, not committed
RESEARCH = os.path.join(HERE, 'research')          # research agents' raw answers, committed
SOLUTION = os.path.join(HERE, 'solution')          # this pipeline's own plate solutions, committed
IMG = os.path.join(REPO, 'public', 'img')          # the full-size pictures the site serves
SITE_DATA = os.path.join(REPO, 'public', 'assets', 'stars')   # what build_site_data.py writes for the site
