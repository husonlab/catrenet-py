"""The random number generators give the numbers that Java gives."""

from catrenet._javarandom import Binomial, JavaRandom, Well19937c, shuffled

BOUNDS = [1, 2, 7, 10, 16, 100, 1000, 6039, 1 << 20, 1000000007]


def test_java_random():
    expected = {
        0: [0, 1, 4, 7, 10, 53, 491, 5088, 626571, 678332847],
        1: [0, 0, 1, 3, 3, 4, 434, 5140, 1014765, 526301741],
        42: [0, 0, 6, 4, 4, 25, 505, 4061, 697878, 196118093],
        123: [0, 0, 6, 9, 4, 57, 834, 5575, 845015, 336528446],
        12300: [0, 0, 4, 8, 6, 75, 174, 5248, 443322, 291563527],
    }
    for seed, numbers in expected.items():
        random = JavaRandom(seed)
        assert [random.next_int(bound) for bound in BOUNDS] == numbers


def test_well19937c():
    expected = {
        1: [0.2787313252014696, 0.4799706618782067, 0.639132984799512, 0.41292608781564977, 0.4054187410389043],
        2: [0.4678312795740849, 0.6450549195049127, 0.8751137628522176, 0.768172932583405, 0.7566451680894752],
        -5: [0.40277515880953874, 0.9722031357966947, 0.20762190837231875, 0.08405426231931745, 0.16050608860200177],
    }
    for seed, numbers in expected.items():
        generator = Well19937c(seed)
        assert [generator.next_double() for _ in numbers] == numbers


def test_binomial():
    expected = {
        1: [1, 2, 2, 2, 2, 2, 1, 1, 2, 2, 3, 1, 1, 2, 3, 5, 1, 0, 3, 1],
        2: [2, 2, 4, 3, 3, 5, 2, 2, 1, 2, 2, 4, 3, 3, 6, 0, 2, 1, 4, 1],
        -5: [2, 5, 1, 0, 1, 4, 1, 3, 0, 2, 0, 0, 2, 3, 4, 1, 2, 4, 1, 3],
    }
    for seed, numbers in expected.items():
        distribution = Binomial(Well19937c(seed), 34, 2.0 / 34)
        assert [distribution.sample() for _ in numbers] == numbers


def test_binomial_extremes():
    assert Binomial(Well19937c(1), 10, 0.0).sample() == 0
    assert Binomial(Well19937c(1), 10, 1.0).sample() == 10
    large = Binomial(Well19937c(1), 100000, 0.02)  # the first probabilities are too small to be represented
    samples = [large.sample() for _ in range(50)]
    assert all(1800 < sample < 2200 for sample in samples)


def test_shuffled():
    items = list(range(10))
    result = shuffled(items, JavaRandom(7))
    assert sorted(result) == items and result != items
    assert shuffled(items, JavaRandom(7)) == result
