import pynucastro as pyna


def network(network_type="amrex"):

    nuc = ["n", "p_nse", "h1", "he3", "he4", "c12", "o16",
           "ne20", "na23", "mg24", "al27", "si28",
           "p31", "s32", "cl35",
           "ar36", "k39", "ca40", "sc43",
           "ti44", "v47", "cr48,56", "mn51,56",
           "fe52-56", "co55,56", "ni56"]

    net = pyna.network_helper(nuc, network_type=network_type, tabular_ordering=["ffn", "oda", "pruet_fuller", "langanke"],
        use_detailed_balance=False)

    intermediate_n_nuc = ["fe53", "fe55"]

    intermediate_ap_pg_nuc = ["cl35", "k39", "sc43", "v47", "mn51", "co55"]

    net.make_nn_g_approx(intermediate_nuclei=intermediate_n_nuc)
    net.remove_nuclei(intermediate_n_nuc)

    net.make_CO_burning_approx(root_nuclei="C")
    net.make_CO_burning_approx(root_nuclei="O")
    net.make_CO_burning_approx(root_nuclei="CO")
    net.remove_nuclei(["na23", "al27", "p31"])

    net.make_ap_pg_approx(intermediate_nuclei=intermediate_ap_pg_nuc)
    net.remove_nuclei(intermediate_ap_pg_nuc)

    if "p_nse" in nuc:
        net.make_nse_protons(40)

    return net
