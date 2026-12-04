import pickle

from lex_earliest_seqs import registry
from lex_earliest_seqs.cache import open_run
from lex_earliest_seqs.zoo.factor_restricted_enots_wolley import (
    FactorRestrictedEnotsWolleyDefinition,
    ReferenceFactorRestrictedEnotsWolleyGenerator,
)
from lex_earliest_seqs.zoo.squarefree_semiprime_enots_wolley import (
    SQUAREFREE_SEMIPRIME_POLICY,
    SquarefreeSemiprimeEnotsWolleyGenerator,
    is_squarefree_semiprime,
)


def test_squarefree_semiprime_enots_wolley_registry_and_prefix():
    definition = registry.resolve("X000003")
    assert isinstance(definition, FactorRestrictedEnotsWolleyDefinition)
    assert definition.x_number == "X000003"
    assert definition.oeis is None
    assert definition.generator_version == 2
    assert definition.factor_policy == SQUAREFREE_SEMIPRIME_POLICY
    assert registry.resolve("semiprime-ew") is definition
    assert registry.resolve("squarefree-semiprime-enots-wolley") is definition
    assert "prime-exponents" in definition.projections

    generator = definition.generator_factory()
    assert isinstance(generator, SquarefreeSemiprimeEnotsWolleyGenerator)
    assert generator.policy == SQUAREFREE_SEMIPRIME_POLICY
    assert SQUAREFREE_SEMIPRIME_POLICY.allowed_omega == frozenset({2})
    assert SQUAREFREE_SEMIPRIME_POLICY.squarefree

    run = open_run(definition, use_cache=False)
    run.ensure(35)
    assert list(run.terms) == [
        1,
        2,
        6,
        15,
        35,
        14,
        22,
        33,
        21,
        91,
        26,
        10,
        55,
        77,
        119,
        34,
        38,
        57,
        39,
        65,
        85,
        51,
        69,
        46,
        58,
        87,
        93,
        62,
        74,
        111,
        123,
        82,
        86,
        129,
        141,
    ]


def test_x000000_closed_form_matches_independent_reference_through_1000_terms():
    optimized = SquarefreeSemiprimeEnotsWolleyGenerator()
    reference = ReferenceFactorRestrictedEnotsWolleyGenerator(policy=SQUAREFREE_SEMIPRIME_POLICY)

    optimized.extend_to(1_000)
    reference.extend_to(1_000)

    assert optimized.terms == reference.terms


def test_x000000_pickle_resume_preserves_closed_form_state():
    optimized = SquarefreeSemiprimeEnotsWolleyGenerator()
    optimized.extend_to(500)
    restored = pickle.loads(pickle.dumps(optimized))
    restored.extend_to(1_000)

    reference = ReferenceFactorRestrictedEnotsWolleyGenerator(policy=SQUAREFREE_SEMIPRIME_POLICY)
    reference.extend_to(1_000)
    assert restored.terms == reference.terms


def test_squarefree_semiprime_predicate_is_policy_backed():
    assert is_squarefree_semiprime(6)
    assert is_squarefree_semiprime(35)
    assert not is_squarefree_semiprime(4)
    assert not is_squarefree_semiprime(12)
