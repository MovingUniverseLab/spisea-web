from app.web_filter_aliases import normalize_web_filter_obs_string


def test_normalize_sdss_cdbs_throughput_names():
    assert normalize_web_filter_obs_string("sdss_g_005_syn.fits") == "sdss,g"
    assert normalize_web_filter_obs_string("sdss_i_005_syn.fits") == "sdss,i"
    assert normalize_web_filter_obs_string("nirc2,J") == "nirc2,J"
    assert normalize_web_filter_obs_string("sdss,r") == "sdss,r"
