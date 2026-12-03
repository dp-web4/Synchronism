"""Display math must not carry English words as bare symbols.

Inside $$...$$, `range` is five variables r·a·n·g·e: the PDF sets them as italic
letters with math spacing and the web build emits one <em> per letter.  Words
belong in \\text{}.  Sub/superscript groups (M_{self}, N_{corr}) are conventional
and not checked.  Found 2026-12-03 in Appendix C (four blocks).
"""

import re
import unittest
from pathlib import Path

SECTIONS = Path(__file__).resolve().parents[1] / "sections"
TEXT_GROUP = re.compile(
    r"\\(?:text|mathrm|textrm|textit|textbf|operatorname|mathit|mbox|mathbf|mathsf|mathtt)\s*\{[^{}]*\}"
)
SCRIPT_GROUP = re.compile(r"[_^]\{[^{}]*\}")
COMMAND = re.compile(r"\\[A-Za-z]+")
WORD = re.compile(r"(?<![A-Za-z\\])[A-Za-z]{4,}(?![A-Za-z])")


def bare_words(source):
    """Yield (line, words) for each display-math block holding bare words."""
    for block in re.finditer(r"\$\$(.+?)\$\$", source, re.S):
        body = TEXT_GROUP.sub(" ", block.group(1))
        body = SCRIPT_GROUP.sub(" ", body)
        body = COMMAND.sub(" ", body)
        words = WORD.findall(body)
        if words:
            yield source.count("\n", 0, block.start()) + 1, words


class MathProse(unittest.TestCase):
    def test_detector(self):
        self.assertEqual(
            [w for _, w in bare_words("$$\nIntensity \\propto C \\quad (range:\\ 0)\n$$")],
            [["Intensity", "range"]],
        )
        self.assertEqual(list(bare_words("$$\n\\text{Intensity} \\propto M_{self}\n$$")), [])

    def test_built_sections(self):
        # index.md is never built (PUBLISHER_CONTEXT §9); meta/ holds changelogs.
        hits = [
            f"{path.relative_to(SECTIONS)}:{line}: {' '.join(words)}"
            for path in sorted(SECTIONS.rglob("*.md"))
            if path.name != "index.md" and "meta" not in path.parts
            for line, words in bare_words(path.read_text(encoding="utf-8"))
        ]
        self.assertEqual(hits, [], "words in display math; wrap them in \\text{}:\n" + "\n".join(hits))


if __name__ == "__main__":
    unittest.main()
