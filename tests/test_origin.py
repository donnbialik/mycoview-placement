"""Where a specimen was collected, from GenBank /country, iNat place text and UNITE area (src/mycoview_placement/origin.py)."""
from mycoview_placement.origin import genbank_origin, inat_origin, origin_of, origins_from_sources


def test_genbank_country_region_year():
    assert genbank_origin("China: Zhejiang, Hangzhou", "12-Aug-2021") == {"country": "China", "region": "Zhejiang", "year": "2021"}
    assert genbank_origin("USA", "") == {"country": "USA"}
    assert genbank_origin("USA: FL", "") == {"country": "USA", "region": "Florida"}
    assert genbank_origin("", "2020") == {"year": "2020"}
    assert genbank_origin("", "") == {}


def test_inat_place_text():
    assert inat_origin("Haliburton, CA-ON, CA") == {"country": "Canada", "region": "Ontario"}
    assert inat_origin("Ninth Line, Essa, ON, CA") == {"country": "Canada", "region": "Ontario"}
    assert inat_origin("North Tustin, CA, USA", "2019-06-11") == {"country": "USA", "region": "California", "year": "2019"}
    assert inat_origin("Keweenaw County, US-MI, US") == {"country": "USA", "region": "Michigan"}
    assert inat_origin("Ricketts Glen State Park, PA") == {"country": "USA", "region": "Pennsylvania"}   # not Panama
    assert inat_origin("Brown County, IN") == {"country": "USA", "region": "Indiana"}                   # not India
    assert inat_origin("Huaura, PE-LR, PE") == {"country": "Peru"}
    assert inat_origin("Kew Gardens, London, England, GB") == {"country": "United Kingdom"}
    assert inat_origin("Missaukee, Michigan, United States") == {"country": "USA", "region": "Michigan"}
    # a bare place name names no country: nothing is guessed
    assert inat_origin("Proud Lake Recreation Area") == {}
    # only country and state are kept, never the street address
    assert inat_origin("368 Sequanota Rd, Jennerstown, PA 15547, USA") == {"country": "USA", "region": "Pennsylvania"}


def test_sources_and_fallbacks():
    src = {"genbank": [{"acc": "AB1.1", "country": "Japan: Kyoto", "collection_date": "2001"},
                       {"acc": "AB2.1", "country": "", "collection_date": "2003"}],
           "inat": [{"id": 7, "place": "Hinckley, OH, US", "observed_on": "2018-07-01"}],
           "unite": [{"reps": [{"acc": "UDB1", "area": "Argentina"}]}]}
    o = origins_from_sources(src)
    assert o["genbank:AB1.1"]["region"] == "Kyoto" and o["unite:UDB1"] == {"country": "Argentina"}
    # a GenBank record without /country takes the country of the iNat observation it cites, keeping its own year
    assert origin_of("genbank:AB2.1", o, note="iNat https://www.inaturalist.org/observations/7 (X, research)") == \
        {"country": "USA", "region": "Ohio", "year": "2003"}
    # a multi-locus tip takes the country of another locus's record of the same specimen
    assert origin_of("genbank:AB2.1", o, records="ITS:AB2.1; LSU:AB1.1")["country"] == "Japan"
