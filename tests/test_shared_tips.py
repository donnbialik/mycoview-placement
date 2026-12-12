from mycoview_placement.provenance import apply_shared_tips


def test_shared_tip_takes_strongest_copy():
    tips = [dict(tip_label="A", seq_id="genbank:A", provenance="unknown"),
            dict(tip_label="B", seq_id="genbank:B", provenance="published")]
    copies = [dict(copy_of_tip="A", seq_id="genbank:C", provenance="unknown"),
              dict(copy_of_tip="A", seq_id="genbank:D", provenance="unknown"),
              dict(copy_of_tip="B", seq_id="genbank:E", provenance="type")]
    # D was confirmed as expert after the tree was built; refset says so now
    prov_now = {"genbank:D": "expert_vouchered", "genbank:E": "unknown"}
    apply_shared_tips(tips, copies, prov_now)
    assert tips[0]["provenance"] == "expert_vouchered" and tips[0]["provenance_from"] == "genbank:D"
    # E's provenance now is unknown (refset wins over the copy table), so B keeps its own
    assert tips[1]["provenance"] == "published" and "provenance_from" not in tips[1]
