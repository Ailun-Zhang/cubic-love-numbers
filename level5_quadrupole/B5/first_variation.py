"""Quotient by q^2, i.e. the exact response linear in a chosen input q."""


def keep_linear_amplitude(G, name):
    index = G.IP0 + G.PARAM_NAMES.index(name)
    original = G.field_equations

    def truncate(series):
        coeffs = [G.SF(G.R.from_dict({mon: v for mon, v in c.p.items() if mon[index] < 2}), c.K)
                  for c in series.c]
        return G.Ser(series.k, series.off, coeffs)

    def equations(ctx, *fields):
        eqs, scalar = original(ctx, *fields)
        if ctx.lin:
            return eqs, scalar
        return {key: truncate(s) for key, s in eqs.items()}, truncate(scalar)

    G.field_equations = equations
