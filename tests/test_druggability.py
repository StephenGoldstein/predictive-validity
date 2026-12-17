from xml.sax.saxutils import escape

from report.druggability import orphanet_prevalence


def estimate(kind: str, cls: str | None, continent: str | None = None) -> str:
    where = f"<PrevalenceContinent><Name>{continent}</Name></PrevalenceContinent>" if continent else ""
    band = f"<PrevalenceClass><Name>{escape(cls)}</Name></PrevalenceClass>" if cls else ""
    return (f"<DisorderPrevalenceAssociation><Prevalence><PrevalenceType><Name>{kind}</Name></PrevalenceType>"
            f"{where}{band}</Prevalence></DisorderPrevalenceAssociation>")


def disorder(code: int, *estimates: str) -> str:
    return (f"<Disorder><DisorderPrevalenceAssociationList>{''.join(estimates)}</DisorderPrevalenceAssociationList>"
            f"<OrphaCode>{code}</OrphaCode></Disorder>")


def prevalence(*disorders: str) -> dict[str, str]:
    xml = f"<NJDBOR><DisorderList>{''.join(disorders)}</DisorderList></NJDBOR>"
    return orphanet_prevalence(xml).set_index("xref_id").prevalence.to_dict()


def test_a_disorder_takes_its_point_prevalence_before_other_kinds_of_estimate():
    got = prevalence(disorder(58, estimate("Annual incidence", "1-9 / 100 000", "Worldwide"),
                              estimate("Point prevalence", "1-9 / 1 000 000", "Europe")))
    assert got == {"Orphanet:58": "1-9 / 1 000 000"}


def test_a_worldwide_estimate_comes_before_a_european_one_and_that_before_a_country():
    got = prevalence(disorder(1, estimate("Point prevalence", "1-5 / 10 000"),
                              estimate("Point prevalence", "1-9 / 100 000", "Europe"),
                              estimate("Point prevalence", "<1 / 1 000 000", "Worldwide")),
                     disorder(2, estimate("Point prevalence", "1-5 / 10 000"),
                              estimate("Point prevalence", "1-9 / 100 000", "Europe")))
    assert got == {"Orphanet:1": "<1 / 1 000 000", "Orphanet:2": "1-9 / 100 000"}


def test_a_disorder_known_only_from_cases_or_families_is_in_the_rarest_class():
    got = prevalence(disorder(3, estimate("Case(s)", None, "Worldwide")),
                     disorder(4, estimate("Family(ies)", None, "Worldwide")),
                     disorder(5, estimate("Case(s)", None, "Worldwide"),
                              estimate("Prevalence at birth", "1-9 / 100 000", "Europe")))
    assert got == {"Orphanet:3": "<1 / 1 000 000", "Orphanet:4": "<1 / 1 000 000", "Orphanet:5": "1-9 / 100 000"}


def test_an_estimate_with_no_known_class_gives_the_disorder_no_prevalence():
    assert prevalence(disorder(6, estimate("Point prevalence", "Unknown", "Worldwide")),
                      disorder(7, estimate("Point prevalence", "Not yet documented", "Worldwide"))) == {}
