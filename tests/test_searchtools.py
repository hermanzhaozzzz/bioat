import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, call

import fire
import pandas as pd
import pytest

from bioat.cli import Cli
from bioat.searchtools import SearchTools

DEBUG = False


@pytest.fixture(params=[False, True], ids=["normal", "manual_verification"])
def scholar_browser(monkeypatch, request):
    item = MagicMock()
    title = MagicMock()
    title.inner_text.return_value = "Cas7-11 paper"
    title.get_attribute.return_value = "https://example.org/cas7-11"
    meta = MagicMock()
    meta.inner_text.return_value = "A Author - Nature, 2021 - Springer"
    citations = MagicMock()
    citations.all_inner_texts.return_value = ["Cited by 18"]
    item.locator.side_effect = {
        "h3 > a": title,
        ".gs_a": meta,
        ".gs_fl": citations,
    }.__getitem__

    page = MagicMock()
    page.locator.return_value.count.return_value = 1
    page.locator.return_value.all.return_value = [item]
    page.content.return_value = ""
    browser = MagicMock()
    browser.new_context.return_value.new_page.return_value = page
    browsers = [browser]
    if request.param:
        blocked_browser = MagicMock()
        blocked_page = blocked_browser.new_context.return_value.new_page.return_value
        blocked_page.locator.return_value.count.return_value = 0
        browsers.insert(0, blocked_browser)

    playwright = MagicMock()
    playwright.chromium.launch.side_effect = browsers
    sync_playwright = MagicMock()
    sync_playwright.return_value.__enter__.return_value = playwright
    monkeypatch.setitem(
        sys.modules,
        "playwright.sync_api",
        SimpleNamespace(sync_playwright=sync_playwright),
    )
    manual_input = MagicMock(return_value="")
    monkeypatch.setattr("builtins.input", manual_input)
    return playwright.chromium.launch, manual_input, request.param


@pytest.mark.parametrize(
    "output_args, expected_output",
    [
        (["-o", "Cas7-11.xlsx"], "Cas7-11.xlsx"),
        (["-o=Cas7-11.xlsx"], "Cas7-11.xlsx"),
        (["--output", "Cas7-11.xlsx"], "Cas7-11.xlsx"),
        (["--output=Cas7-11.xlsx"], "Cas7-11.xlsx"),
        (["-o", "short.xlsx", "--output", "long.xlsx"], "long.xlsx"),
        ([], None),
    ],
)
def test_google_scholar_cli_output(
    monkeypatch, capsys, scholar_browser, output_args, expected_output
):
    saved = {}

    def capture_excel(frame, path, *, index):
        saved.update(frame=frame.copy(), path=path, index=index)

    monkeypatch.setattr(pd.DataFrame, "to_excel", capture_excel)
    fire.Fire(
        Cli(),
        command=[
            "search",
            "google_scholar",
            "Cas7-11",
            *output_args,
            "--n_results=10",
            "--end_year=2026",
        ],
    )

    stdout = capsys.readouterr().out
    if expected_output is None:
        assert not saved
        assert "Author" in stdout
    else:
        assert saved["path"] == Path(expected_output)
        assert saved["index"] is False
        assert saved["frame"]["Title"].tolist() == ["Cas7-11 paper"]
        assert saved["frame"]["Citations"].tolist() == [18]
        assert saved["frame"]["CitePerYear"].tolist() == [3]
        assert stdout == ""

    launch, manual_input, verification_required = scholar_browser
    expected_launches = [call(headless=True)]
    if verification_required:
        expected_launches.append(call(headless=False))
        manual_input.assert_called_once()
    else:
        manual_input.assert_not_called()
    assert launch.call_args_list == expected_launches


def test_google_scholar_dataframe_structure():
    if not DEBUG:
        pytest.skip("Skipping...")
    tool = SearchTools()
    df = tool.google_scholar(
        keyword="prime editing",
        n_results=10,
        plot=False,
        output=None,
        sort_by="CitePerYear",
        _for_test=True,
    )
    assert isinstance(df, pd.DataFrame)
    assert set(df.columns) == {
        "Author",
        "Citations",
        "CitePerYear",
        "Year",
        "Venue",
        "Title",
        "Publisher",
        "Source",
    }
    assert len(df) > 0
    assert df["CitePerYear"].dtype in [int, float]


@pytest.mark.parametrize(
    "ext, save_fn",
    [
        (".csv", pd.read_csv),
        (".tsv", lambda f: pd.read_csv(f, sep="\t")),
        (".xlsx", pd.read_excel),
    ],
)
def test_save_table(ext, save_fn, tmp_path):
    if not DEBUG:
        pytest.skip("Skipping...")
    tool = SearchTools()
    filepath = tmp_path / Path(f"output{ext}")
    tool.google_scholar(keyword="CRISPR", n_results=10, output=filepath)
    assert Path.exists(filepath)
    df_loaded = save_fn(filepath)
    assert isinstance(df_loaded, pd.DataFrame)
    assert "Title" in df_loaded.columns


def test_plot_show_called(monkeypatch):
    if not DEBUG:
        pytest.skip("Skipping...")
    import matplotlib.pyplot as plt

    called = {"show": False}

    def fake_show():
        called["show"] = True

    monkeypatch.setattr(plt, "show", fake_show)
    tool = SearchTools()
    _ = tool.google_scholar(keyword="CRISPR", n_results=10, plot=True)
    assert called["show"] is True


def test_plot_show_not_called(monkeypatch):
    if not DEBUG:
        pytest.skip("Skipping...")
    import matplotlib.pyplot as plt

    called = {"show": False}

    def fake_show():
        called["show"] = True

    monkeypatch.setattr(plt, "show", fake_show)
    tool = SearchTools()
    _ = tool.google_scholar(keyword="CRISPR", n_results=10, plot=False)
    assert called["show"] is False


def test_invalid_output_format():
    if not DEBUG:
        pytest.skip("Skipping...")
    tool = SearchTools()
    with pytest.raises(Exception):  # noqa
        tool.google_scholar(keyword="CRISPR", n_results=10, output="result.txt")
