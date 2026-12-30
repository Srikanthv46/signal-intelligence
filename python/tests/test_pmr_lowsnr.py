"""pmr_digital at low SNR: TETRA pi/4-DQPSK demodulation keeps one carrier quarter across its blocks, the soft
training-sequence fold on the 510-bit slot verifies a synthetic downlink at 0 dB in 25 kHz and stays quiet on noise,
the vectorised BSCH Viterbi equals the reference loop, and the noise-corrected envelope CV passes a 4FSK-like
constant envelope at 0 dB."""
import numpy as np

from spectrum_intel.receivers.pmr_digital import detector as D, tetra as T

FS = T.SR * T.SPS
POS = 230                                        # training sequence start bit in every slot


def _tetra(n_slots, snr_db, cfo, rng):
    bits = rng.integers(0, 2, n_slots * T.SLOT_BITS).astype(np.int8)
    for k in range(n_slots):
        bits[k * T.SLOT_BITS + POS:k * T.SLOT_BITS + POS + len(T.N_TS)] = T.N_TS
    d = bits.reshape(-1, 2)
    step = np.select([(d[:, 0] == 0) & (d[:, 1] == 0), (d[:, 0] == 0) & (d[:, 1] == 1), (d[:, 0] == 1) & (d[:, 1] == 0)],
                     [np.pi / 4, 3 * np.pi / 4, -np.pi / 4], -3 * np.pi / 4)
    sym = np.exp(1j * np.concatenate([[0.0], np.cumsum(step)]))
    up = np.zeros(len(sym) * T.SPS, complex)
    up[::T.SPS] = sym
    x = np.convolve(up, T.rrc(0.35, T.SPS), "same")
    x *= np.exp(2j * np.pi * cfo / FS * np.arange(len(x)))
    p = np.mean(np.abs(x) ** 2)
    nv = p * 10 ** (-snr_db / 10) * FS / 25e3                     # snr in 25 kHz
    return (x + np.sqrt(nv / 2) * (rng.standard_normal(len(x)) + 1j * rng.standard_normal(len(x)))).astype(np.complex64)


def _best_fold(y):
    best = None
    for q in (0, -1, 1):
        bits, soft, _, _ = T.demod(y, q)
        f = T.slot_fold(np.maximum(T.soft_corr(soft, T.N_TS), T.soft_corr(soft, T.P_TS)))
        hits = [h for h, _ in T.find_training(bits)["normal"]]
        if best is None or f[1] > best[0][1]:
            best = (f, hits)
    return best


def test_one_quarter_across_blocks():
    # +300 Hz: a positive per-block residual, which used to wrap a quarter turn off in some blocks
    f, hits = _best_fold(_tetra(30, 20.0, 300.0, np.random.default_rng(1)))
    assert f[1] >= D.FOLD_Z
    assert T.slot_consistent(hits) >= 28                      # (almost) every slot's training on one phase


def test_fold_verifies_at_0db_and_not_on_noise():
    rng = np.random.default_rng(2)
    f, _ = _best_fold(_tetra(30, 0.0, -700.0, rng))
    assert f[1] >= D.FOLD_Z
    for s in range(4):
        n = 30 * T.SLOT_BITS // 2 * T.SPS
        noise = ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)).astype(np.complex64)
        assert _best_fold(noise)[0][1] < D.FOLD_Z


def _viterbi_loop(v, n):
    pm = np.full(16, -1e9)
    pm[0] = 0.0
    prev = np.zeros((n, 16), np.int16)
    pbit = np.zeros((n, 16), np.int8)
    for k in range(n):
        m = pm[:, None] + T._TR_OUT @ v[4 * k:4 * k + 4]
        new = np.full(16, -1e9)
        for u in (0, 1):
            t = T._TR_NXT[:, u]
            for s in range(16):
                if m[s, u] > new[t[s]]:
                    new[t[s]], prev[k, t[s]], pbit[k, t[s]] = m[s, u], s, u
        pm = new
    s, bits = 0, np.zeros(n, np.int8)
    for k in range(n - 1, -1, -1):
        bits[k] = pbit[k, s]
        s = prev[k, s]
    return bits


def test_viterbi_vectorised_equals_loop():
    rng = np.random.default_rng(3)
    for i in range(60):
        v = rng.standard_normal(320) * (1 + i % 3)
        v[rng.random(320) < 0.3] = 0
        assert np.array_equal(T.viterbi(v, 80), _viterbi_loop(v, 80))


def test_env_cv_noise_corrected():
    rng = np.random.default_rng(4)
    n = 48000
    ph = np.cumsum(rng.choice([-3, -1, 1, 3], n) * 0.08)
    y = np.exp(1j * ph) + (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)     # 0 dB
    assert float(np.std(np.abs(y)) / np.mean(np.abs(y))) > D.MAX_ENV_CV                          # raw CV fails
    assert D._env_cv(y, 1.0) <= D.MAX_ENV_CV
    am = (1 + 0.8 * np.sin(np.arange(n) / 7)) * np.exp(1j * ph) + (rng.standard_normal(n) + 1j * rng.standard_normal(n)) / np.sqrt(2)
    assert D._env_cv(am, 1.0) > D.MAX_ENV_CV                                                      # AM still refused
