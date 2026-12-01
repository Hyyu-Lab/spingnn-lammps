"""Training-only geometry weights; evaluation uses frozen coefficients."""

import numpy as np

from .geometry import ORDERS


def learn_basis(records):
    q = (
        np.mean(
            [np.mean(r["SS"] / r["ns"][:, None, None], axis=0) for r in records], axis=0
        )
        - np.eye(3) / 3
    )
    d = np.mean([r["shell_D"].mean(0) for r in records], axis=0)
    w = np.mean([r["shell_w"].mean(0) for r in records], axis=0)
    factor = np.array([2 * l * (l + 1) for l in ORDERS])[:, None]
    weights = np.divide(
        d / factor, w[None, :], out=np.zeros_like(d), where=w[None, :] > 0
    )
    shell_ss = np.mean([r["shell_SS"].mean(0) for r in records], axis=0)
    shell_w = np.mean([r["shell_w"].mean(0) for r in records], axis=0)
    A = np.divide(
        shell_ss,
        shell_w[:, None, None],
        out=np.zeros_like(shell_ss),
        where=shell_w[:, None, None] > 0,
    )
    return {"q": q, "weights": weights, "A": A}


def evaluate_basis(r, basis):
    q = basis["q"]
    weights = basis["weights"]
    A = basis["A"]
    n_a = np.einsum("tsab,sab->ts", r["shell_AN"], A)
    d_a = 4 * np.einsum("tsab,sab->ts", r["shell_SS"], A)
    n = np.column_stack(
        [
            r["N"],
            np.einsum("tij,ij->t", r["FS"], q),
            np.einsum("tls,ls->tl", r["shell_N"], weights),
            n_a,
        ]
    )
    d = np.column_stack(
        [
            r["D"],
            3 * np.einsum("tij,ij->t", r["SS"], q) - r["ns"] * np.trace(q),
            np.einsum("tls,ls->tl", r["shell_D"], weights),
            d_a,
        ]
    )
    return n, d


def upper_bounds(r, basis):
    """Per-frame deterministic D bounds for the v1.2 numerical-zero gate."""
    q = basis["q"]
    weights = basis["weights"]
    A = basis["A"]
    np.mean(r["U_fixed"], axis=0)
    uq = np.full(len(r["ns"]), 3 * np.linalg.norm(q, 2) * float(np.mean(r["ns"])))
    ushell = np.sum(
        2
        * np.asarray(ORDERS)[:, None]
        * (np.asarray(ORDERS)[:, None] + 1)
        * np.abs(weights)
        * r["shell_w"][:, None, :],
        axis=2,
    )
    ua = 4 * np.linalg.norm(A, 2, axis=(1, 2))[None, :] * r["shell_w"]
    return np.column_stack([r["U_fixed"], uq, ushell, ua])


def learned_names(records):
    count = records[0]["shell_w"].shape[1]
    return (
        ["learn_Q2"]
        + ["learn_shell_l" + str(k) for k in ORDERS]
        + ["learn_A_shell_" + str(k) for k in range(count)]
    )


def coefficient_proof(r, basis):
    """Shared primitive-pair provenance; moment evaluation itself is unchanged.

    Fixed pair sums use g-1 additions; weighted shell dots use 2*g-1
    operations. Tensor dots use 9 products and 8 additions. The quadratic
    denominator adds scaling, a three-entry trace, and subtraction (22 total).
    Treating stored sufficient statistics as exact input floats avoids making
    any unproved statement about their earlier geometric accumulation.
    """
    from .quotient import gamma, positive_dot

    count, groups = r["shell_w"].shape
    pair_size = len(ORDERS) * groups
    primitive_count = pair_size + 3 + 9 + 9*groups
    channels = len(r["N"][0]) + 1 + len(ORDERS) + groups
    c = np.zeros((channels, primitive_count))
    for j in range(len(ORDERS)):
        c[j, j*groups:(j+1)*groups] = 1
        c[8+j, j*groups:(j+1)*groups] = basis["weights"][j]
    c[4:7, pair_size:pair_size+3] = np.eye(3)
    c[7, pair_size+3:pair_size+12] = basis["q"].ravel()
    for j in range(groups):
        start = pair_size + 12 + 9*j
        c[12+j, start:start+9] = basis["A"][j].ravel()
    qd = 3*r["SS"] - r["ns"][:, None, None]*np.eye(3)
    raw_n = np.column_stack([r["shell_N"].reshape(count, -1), r["N"][:, 4:7],
                             r["FS"].reshape(count, -1), r["shell_AN"].reshape(count, -1)])
    raw_d = np.column_stack([r["shell_D"].reshape(count, -1), r["D"][:, 4:7],
                             qd.reshape(count, -1), (4*r["shell_SS"]).reshape(count, -1)])
    error_d = np.zeros_like(raw_d)
    qd_magnitude = np.nextafter(np.nextafter(3*abs(r["SS"]), np.inf) +
                               r["ns"][:, None, None]*np.eye(3), np.inf)
    error_d[:, pair_size+3:pair_size+12] = np.nextafter(
        gamma(2)*qd_magnitude, np.inf).reshape(count, -1)
    magnitude_d = positive_dot(abs(raw_d), abs(c))
    # The actual expression subtracts ns*trace(q) following the SS dot.
    # Its rounding must scale with the pre-cancellation terms.
    q_abs = abs(basis["q"])
    dot_mag = positive_dot(abs(r["SS"]).reshape(count, -1), q_abs.reshape(1, -1))[:, 0]
    trace_mag = positive_dot(np.ones((1, 3)), np.diag(q_abs)[None, :])[0, 0]
    magnitude_d[:, 7] = np.nextafter(np.nextafter(3*dot_mag, np.inf) +
                                    np.nextafter(r["ns"]*trace_mag, np.inf), np.inf)
    n_ops = [groups-1]*4 + [0]*3 + [17] + [2*groups-1]*4 + [17]*groups
    d_ops = [groups-1]*4 + [0]*3 + [22] + [2*groups-1]*4 + [18]*groups
    return dict(coefficients=c, raw_N=raw_n, raw_D=raw_d,
                error_D=error_d, magnitude_D=magnitude_d,
                operations_N=n_ops, operations_D=d_ops)
