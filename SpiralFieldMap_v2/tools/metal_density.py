"""Sample published condensed-metal equations of state at one atmosphere."""
from math import exp, expm1, log1p

PRESSURE_PA = 101325
# See the source locators attached to each generated row.
MODELS = {
    "Al": {
        "mass_g_mol": 26.9815386, "melt": 933.473, "solid_min": 10, "liquid_max": 2360,
        "source": "Kozyrev and Gordeev (2022), Metals 12, 1346",
        "url": "https://doi.org/10.3390/met12081346",
        "solid": (9.87109, (2.4646e-5, 4.5046e-5, 1.5699e-4),
                  (191.6603, 368.4523, 4244.7220), 2.4407e-8, 1.840799),
        "liquid": (10.20834, -1.0952e-4, -1.0672e-10, 3.5504e-13),
        "bulk": {
            "solid": (4.69557, 795.69, (0.10356, 5.3621), (225.08, 3980.5)),
            "liquid": (5.22253, 538.96, (0.14097, 2.5298), (676.33, 2668.4)),
        },
        "locators": {"solid": "Table 3, eqs. 8, 9, 12", "liquid": "Table 4, eqs. 8, 10, 12"},
    },
    "Pb": {
        "mass_g_mol": 207.2, "melt": 600.612, "solid_min": 50, "liquid_max": 1600,
        "source": "Kozyrev and Gordeev (2022), Metals 12, 16",
        "url": "https://doi.org/10.3390/met12010016",
        "solid": (17.8754, (6.3894e-5, 2.1486e-5, 1.1473e-4),
                  (71.1214, 1949.26, 4117.35), 2.0082e-6, 1.36326),
        "liquid": (18.2152, -1.0094e-4, -4.6828e-9, 5.6664e-13),
        "bulk": {
            "solid": (5.25202, 489.03, 3.8676e-4, 6.3173e-7),
            "liquid": (5.59745, 451.01, 5.8382e-4, 4.1329e-7),
        },
        "locators": {"solid": "Table 4, eqs. 10–12", "liquid": "Table 5, eqs. 10, 11, 13"},
    },
}


def density(symbol, phase, kelvin):
    model = MODELS[symbol]
    if phase == "solid":
        volume, weights, theta, g, power = model["solid"]
        expansion = sum(x * t / expm1(t / kelvin) for x, t in zip(weights, theta))
        volume *= exp(expansion + g * kelvin**power)
    else:
        volume, a, b, c = model["liquid"]
        volume /= 1 + a * kelvin + b * kelvin**2 + c * kelvin**3

    n, bulk_kbar, first, second = model["bulk"][phase]
    if symbol == "Al":
        bulk_kbar /= 1 + sum(s / expm1(w / kelvin) for s, w in zip(first, second))
    else:
        bulk_kbar /= 1 + first * kelvin + second * kelvin**2
    # Invert the papers' Tait pressure equation and convert cm³/mol to density.
    order = n + 1
    volume *= 1 - log1p(order * PRESSURE_PA / (bulk_kbar * 1e8)) / order
    return 1000 * model["mass_g_mol"] / volume


def metal_rows(retrieved):
    for symbol, model in MODELS.items():
        melt = model["melt"]
        for phase, low, high in (
            ("solid", model["solid_min"], melt), ("liquid", melt, model["liquid_max"])
        ):
            temperatures = {low, high, *range(int(low) + 1, int(high), 5)}
            if phase == "solid":
                temperatures.update((288.15, 298.15))
            for kelvin in sorted(temperatures):
                yield dict(
                    symbol=symbol, species=symbol, phase=phase, temperature_K=kelvin,
                    pressure_Pa=PRESSURE_PA, density_kg_m3=f"{density(symbol, phase, kelvin):.6f}",
                    uncertainty_kg_m3="", method="sampled published equation of state",
                    source=model["source"], url=model["url"], table_or_page=model["locators"][phase],
                    retrieved=retrieved, review_status="verified", used="yes",
                    note=f"Tait equation evaluated at 1 atm. Imported {phase} interval: {low:g}–{high:g} K.",
                )


def copper_rows(retrieved):
    def length_ratio(kelvin):
        celsius = kelvin - 273.15
        return 1 + (16.34 * celsius + 0.00413 * celsius**2) * 1e-6

    anchor = length_ratio(293.2)
    for kelvin in sorted({224.15, 578.15, 288.15, 293.2, *range(225, 579, 5)}):
        rho = 8933 * (anchor / length_ratio(kelvin))**3
        yield dict(
            symbol="Cu", species="Cu", phase="solid", temperature_K=kelvin,
            pressure_Pa=PRESSURE_PA, density_kg_m3=f"{rho:.6f}", uncertainty_kg_m3="",
            method="density derived from measured linear expansion",
            source="Bureau of Standards Circular 73 (1922) and Matula (1979)",
            url="https://nvlpubs.nist.gov/nistpubs/Legacy/circ/nbscircular73e2.pdf",
            table_or_page="Circular 73 (2nd ed.), p. 28; Matula, Table 1, p. 1159",
            retrieved=retrieved, review_status="verified", used="yes",
            note="Ambient-pressure approximation. Isotropic expansion of 99.968% electrolytic copper. "
                 "Density anchor 8933 kg/m3 at 293.2 K: https://srd.nist.gov/jpcrdreprint/1.555614.pdf",
        )

    # D_ref column reproduced by Schmon et al. The first fully liquid row above
    # the app's 1357.77 K phase threshold is at 1400 K.
    reference_densities = (
        7962, 7921, 7881, 7840, 7799, 7758, 7717, 7676, 7635, 7594, 7553,
        7512, 7471, 7430, 7389, 7348, 7307, 7266, 7225, 7184, 7143,
    )
    for kelvin, rho in zip(range(1400, 2401, 50), reference_densities):
        yield dict(
            symbol="Cu", species="Cu", phase="liquid", temperature_K=kelvin,
            pressure_Pa=PRESSURE_PA, density_kg_m3=rho, uncertainty_kg_m3=f"{rho * .013:.2f}",
            method="tabulated reference correlation",
            source="Assael et al. (2010), tabulated by Schmon et al. (2015)",
            url="https://www.tugraz.at/fileadmin/user_upload/Institute/IEP/Thermophysics_Group/Files/DA-schmon_alexander_2016.pdf",
            table_or_page="Chapter 9, Table 1, D_ref column, pp. 113–114",
            retrieved=retrieved, review_status="verified", used="yes",
            note="Ambient-pressure approximation. Reference correlation at https://doi.org/10.1063/1.3467496. "
                 "Reported 1.3% at 95% confidence. Retained 1400–2400 K tabulated points.",
        )
