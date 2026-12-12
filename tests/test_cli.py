from mycoview_placement import cli


def test_identity_command(tmp_path, capsys):
    q = tmp_path / "q.fasta"
    r = tmp_path / "r.fasta"
    q.write_text(">q\nACGTACGTTTGACCAGTACGATCGATCGGA\n")
    r.write_text(">same\nACGTACGTTTGACCAGTACGATCGATCGGA\n>one_off\nACGTACGTTTGACCAGTACCATCGATCGGA\n")
    assert cli.main(["identity", str(q), str(r)]) == 0
    lines = capsys.readouterr().out.strip().splitlines()
    assert lines[0].startswith("query\treference\tadjusted_identity")
    assert lines[1].split("\t")[1] == "same" and lines[1].split("\t")[2] == "1.0000"
    assert lines[2].split("\t")[1] == "one_off" and float(lines[2].split("\t")[2]) < 1


def test_version(capsys):
    assert cli.main(["version"]) == 0
    from mycoview_placement import RULES_VERSION
    assert f"identity rules {RULES_VERSION}" in capsys.readouterr().out
