"""Shared locations and imports for the organized Meeting 13 folder."""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
CODE = Path(__file__).resolve().parent
MEETING = CODE.parent
PROJECT = MEETING.parent
DATA = MEETING / "data"
FIGURES = MEETING / "figures"
CHECKS = DATA / "checks"
PREVIEWS = FIGURES / "previews"

for directory in (MEETING, CODE):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
dependencies = PROJECT / ".analysis_deps"
if sys.version_info[:2] == (3, 12) and dependencies.is_dir():
    sys.path.insert(0, str(dependencies))
for directory in (DATA, FIGURES, CHECKS, PREVIEWS):
    directory.mkdir(parents=True, exist_ok=True)
