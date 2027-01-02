"""The Runner of t60_pipeline.py (explicit lands through harness.ringed), importable without running t60."""
import sys
import time

import numpy as np

import harness  # puts base/ first on sys.path
import vb
import vh

HZ = np.array([1e5, 2e8])


class Runner(vh.Runner):
    spec = None

    def _tri(self, polygon, pitch, contacts, seeds=None, clear=None):
        if self.spec is None or clear is None or not len(contacts):
            return super()._tri(polygon, pitch, contacts, seeds, clear)
        clear = np.broadcast_to(np.asarray(clear, float), (len(contacts),))
        return harness.ringed(polygon, pitch * self.scale, np.asarray(contacts, float), seeds, clear, self.spec, tri=vh.TRI)


