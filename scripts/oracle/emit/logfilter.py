"""What level a `FALAK_LOG` value, and falak_log_init_with_level's default, give falak (D14, ADR 007 row 21).

`rust_level` transcribes tracing-subscriber 0.3.23's EnvFilter (src/filter/env/directive.rs: `Directive::parse` and its order;
builder.rs: `parse`, `parse_lossy` and the default directive) for directives without spans. `level` and `lenient` are the port's: Rust's
answer for the lists whose items are level words and `falak` directives, which is one level for the whole library, and a refusal, or a
passing over, of every other item. (tara 2.1.0's model/logfilter.py, with 1.1.0's lossy default added.)
"""
import re

LEVELS = ("off", "error", "warn", "info", "debug", "trace")          # Rust's numbers, which are sakshi's SK_*
ERROR, TRACE = 1, 5
TARGETS = [f"falak::{m}" for m in ("kepler", "orbit", "propagate", "nbody", "transfer")]


def level_word(text):
    """LevelFilter::from_str: a number (usize's parse takes a leading `+`), or a name in any ASCII case; None if neither."""
    if re.fullmatch(r"\+?[0-9]+", text, re.ASCII):
        return int(text) if int(text) <= TRACE else None
    name = "".join(chr(ord(c) + 32) if "A" <= c <= "Z" else c for c in text)
    return LEVELS.index(name) if name in LEVELS else None


def directive(item):
    """(target or None, level) of one item, or None where Rust refuses it. Spans and fields are not modelled."""
    if item != item.strip() or "[" in item:
        raise ValueError(f"not modelled: {item!r}")
    if item[0] not in "-:_" and not item[0].isalnum():
        return None
    target, eq, word = item.partition("=")
    if eq:
        lv = TRACE if word == "" else level_word(word)
        return None if lv is None else (target, lv)
    lv = level_word(item)
    return (item, TRACE) if lv is None else (None, lv)


def rust_level(text, target, lossy=False):
    """The level EnvFilter gives `target`: 0 (off) when no directive matches. None: the list is refused. With `lossy`, which is
    `EnvFilter::new`, a refused item is passed over, and a list with no directive left is ERROR."""
    found = {}
    for item in filter(None, text.split(",")):
        d = directive(item)
        if d is None and not lossy:
            return None
        if d is not None:
            found[d[0]] = d[1]                                       # an equal directive replaces the earlier one
    if lossy and not found:
        return ERROR
    best = max((t for t in found if t is not None and target.startswith(t)), key=len, default=None)
    return found.get(best, 0)


def understood(item):
    """Whether the port reads the item: a level word, or falak and perhaps a level."""
    target, eq, word = item.partition("=")
    if target == "falak" and (word == "" or level_word(word) is not None):
        return True
    return not eq and item[0] != "+" and level_word(item) is not None


def one(levels, text):
    assert len(levels) == 1, (text, levels)
    return levels.pop()


def level(text):
    """The port's level for a `FALAK_LOG` value, or None: refused, so the default applies."""
    if not all(map(understood, filter(None, text.split(",")))):
        return None
    return one({rust_level(text, t) for t in TARGETS}, text)


def lenient(text):
    """The port's level for a default: the items it understands, by Rust's lossy rule. Rust gives off where all that a list
    has is another target's, and the port ERROR; falak has no event at ERROR, so what it logs is the same."""
    kept = ",".join(i for i in text.split(",") if i and understood(i))
    return one({rust_level(kept, t, lossy=True) for t in TARGETS}, text)


def self_checks():
    for text, want in (("", 0), (",", 0), ("debug", 4), ("DEBUG,info", 3), ("falak", 5), ("falak=", 5), ("falak=off,debug", 0),
                       ("falak=debug,falak=warn", 2), ("warn,falak=+3", 3), ("05", 5), ("6", None), ("+3", None), (" debug", None),
                       ("falak::kepler=debug", None), ("other=debug", None), ("fal=debug", None), ("debugg", None)):
        assert level(text) == want, (text, level(text))
    for text, want in (("info", 3), ("", 1), (",", 1), ("debug,6", 4), ("+3", 1), ("falak=6,warn", 2), ("off", 0), ("falak", 5), ("=", 1)):
        assert lenient(text) == want == rust_level(text, TARGETS[0], lossy=True), (text, lenient(text))
    # Rust takes any other word for another library's target, and then falak has no directive and is off.
    assert (lenient("verbose"), rust_level("verbose", TARGETS[0], lossy=True)) == (1, 0)
    assert rust_level("other=debug", "falak::orbit") == 0 and rust_level("fal=debug", "falak::orbit") == 4
