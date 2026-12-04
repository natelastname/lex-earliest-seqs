from dataclasses import dataclass, field, replace

import pytest

from lex_earliest_seqs.core import SequenceDefinition, SequenceRegistry, SequenceRun
from lex_earliest_seqs.object_space import PositiveIntegers


@dataclass
class CountingGenerator:
    terms: list[int] = field(default_factory=list)

    def extend_to(self, count: int) -> None:
        while len(self.terms) < count:
            self.terms.append(len(self.terms) + 1)


def definition() -> SequenceDefinition[int]:
    return SequenceDefinition(
        x_number="X000042",
        name="Counting",
        aliases=("count",),
        generator_factory=CountingGenerator,
        object_space=PositiveIntegers(),
        offset=1,
    )


def test_position_subscript_and_object_rank_are_distinct_fields():
    run = SequenceRun(definition(), CountingGenerator())
    record = run.record_at_position(4)
    assert record.position == 4
    assert record.subscript == 5
    assert record.object_rank == 4
    assert record.value == 5


def test_registry_resolves_id_name_and_alias():
    sequence_registry = SequenceRegistry()
    item = replace(definition(), oeis="A000027")
    sequence_registry.register(item)

    for lookup in ("x000042", " a000027 ", "Counting", "count"):
        assert sequence_registry.resolve(lookup) is item


def test_sequence_definition_validates_x_number_and_oeis():
    with pytest.raises(ValueError, match="x_number"):
        replace(definition(), x_number="A000027")
    with pytest.raises(ValueError, match="oeis"):
        replace(definition(), oeis="X000042")


def test_invalid_subscript_fails():
    run = SequenceRun(definition(), CountingGenerator())
    with pytest.raises(IndexError):
        run.at_subscript(0)


def test_ensure_reports_monotone_computation_progress():
    run = SequenceRun(definition(), CountingGenerator())
    events: list[tuple[int, int]] = []

    run.ensure(7, progress=lambda current, total: events.append((current, total)))

    assert events[0] == (0, 7)
    assert events[-1] == (7, 7)
    assert all(total == 7 for _, total in events)
    assert [current for current, _ in events] == sorted(
        current for current, _ in events
    )
