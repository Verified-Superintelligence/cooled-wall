"""Small falsification tests for the rational checker."""
from copy import deepcopy
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import json
import thermal

data = json.loads(Path(__file__).with_name('witness.json').read_text())
for key, check in [('1/1',thermal.run),('48107880/100000000',thermal.crossover),('3/10',thermal.global_switch)]:
    bad = deepcopy(data)
    bad[key][0] += 10**55
    try:
        with redirect_stdout(StringIO()):
            check(bad)
    except ValueError as error:
        print('Rejected changed log coefficient at',key,'because of',error)
    else:
        raise RuntimeError('accepted a corrupted witness at '+key)
