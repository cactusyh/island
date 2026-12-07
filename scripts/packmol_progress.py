"""Incremental PACKMOL GENCAN observations, including incomplete log writes."""

import math
import re


class Progress:
    def __init__(self):
        self.pending = ""
        self.loop = None
        self.best = None
        self.stagnant = 0
        self.completed = 0

    def feed(self, text):
        lines = (self.pending + text).split("\n")
        self.pending = lines.pop()
        events = []
        for line in lines:
            match = re.search(r"Starting GENCAN loop:\s*(\d+)", line)
            if match:
                self.loop = int(match[1])
            match = re.search(
                r"Function value from last GENCAN loop:\s*f\s*=\s*(\S+)", line
            )
            if match:
                value = float(match[1].replace("D", "E").replace("d", "e"))
                if not math.isfinite(value) or value < 0 or self.loop is None:
                    raise ValueError("Invalid PACKMOL objective observation")
                improved = self.best is None or value < self.best * (1 - 1e-6)
                if improved:
                    self.best = value
                    self.stagnant = 0
                else:
                    self.stagnant += 1
                self.completed += 1
                events.append(
                    {
                        "loop": self.loop,
                        "objective": value,
                        "best_observed_objective": self.best,
                        "stagnant_loops": self.stagnant,
                        "completed_loops": self.completed,
                    }
                )
        return events
