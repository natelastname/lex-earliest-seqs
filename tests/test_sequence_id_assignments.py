from lex_earliest_seqs import registry


def test_registered_sequences_have_x_numbers_in_project_order():
    numbers = [definition.x_number for definition in registry]
    assert numbers == [f"X{index:06d}" for index in range(len(numbers))]


def test_oeis_numbers_are_optional_and_resolve_to_the_same_definition():
    expected = {
        "X000000": "A336957",
        "X000001": "A338833",
        "X000002": "A399457",
        "X000004": "A399694",
        "X000018": "A357578",
    }

    assert {item.x_number: item.oeis for item in registry if item.oeis} == expected
    for x_number, oeis in expected.items():
        assert registry.resolve(x_number) is registry.resolve(oeis)


def test_builtins_have_descriptions_and_resolvable_aliases():
    for definition in registry:
        assert definition.description.strip()
        assert definition.aliases
        for alias in definition.aliases:
            assert registry.resolve(alias) is definition
