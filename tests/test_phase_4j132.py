from scripts.audit_j132_graph_gaps import observations, rank


def test_input_and_graph_counts_differ_for_equivalent_inputs():
    cases = {
        "A": {"graph": "g", "observations": ["a", "b"]},
        "B": {"graph": "g", "observations": ["b"]},
        "C": {"graph": "h", "observations": []},
    }
    assert rank(cases, {"b"}) == {
        "ids": ["A", "B"],
        "distinct_graphs": 1,
        "only_reported_ids": ["B"],
        "cooccurring_inputs": {"a": 1},
    }


def test_typed_term_does_not_inherit_typing_site():
    f = {
        "categories": ["charge_increment", "atom_typing"],
        "source_sites": [3],
        "environments": [{"site_id": 3, "fragment": "cc(Br)c", "element": "Br"}],
        "polymer_context": {"sites": [{"site_id": 3, "roles": ["repeat_junction"]}]},
        "diagnostic": "increment pair {x, y} not found",
    }
    labels, sites = observations(f)
    assert labels == ["charge_increment x:y", "site cc(Br)c"]
    assert sites == [
        {
            "site_id": 3,
            "fragment": "cc(Br)c",
            "element": "Br",
            "roles": ["repeat_junction"],
        }
    ]
