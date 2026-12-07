"""addmodel predicts the sky model into a column the way Flint uses it"""

from __future__ import annotations

import numpy as np
import pytest
from casacore.tables import table

from tests import msgen
from tests.runner import addmodel_args, run


@pytest.mark.parametrize("mode", ["a", "s", "c", "z"])
def test_addmodel_modes(cal_ms_factory, bins, mode):
    """Each mode combines DATA with the predicted model as documented"""
    ms_path, _ = cal_ms_factory()
    before = msgen.get_column(ms_path, "DATA")
    model = msgen.get_column(ms_path, "MODEL_DATA")
    ant1, ant2 = msgen.antennas(ms_path)
    cross = ant1 != ant2

    run(bins.addmodel, addmodel_args(ms_path, mode=mode))
    after = msgen.get_column(ms_path, "DATA")

    expected = {
        "a": before + model,
        "s": before - model,
        "c": model,
        "z": np.zeros_like(model),
    }[mode]
    scale = np.max(np.abs(model[cross]))
    np.testing.assert_allclose(after[cross], expected[cross], atol=1e-5 * scale)
    # addmodel never predicts autocorrelations, so an existing column keeps them
    np.testing.assert_array_equal(after[~cross], before[~cross])


def test_addmodel_new_column(cal_ms_factory, bins):
    """A column that does not exist yet is created (Flint's MODEL_DATA use)"""
    ms_path, _ = cal_ms_factory()
    model = msgen.get_column(ms_path, "MODEL_DATA")
    ant1, ant2 = msgen.antennas(ms_path)
    cross = ant1 != ant2

    run(bins.addmodel, addmodel_args(ms_path, datacolumn="NEW_MODEL", mode="c"))
    predicted = msgen.get_column(ms_path, "NEW_MODEL")

    assert predicted.shape == model.shape
    np.testing.assert_array_equal(predicted[cross], model[cross])


def test_addmodel_new_column_autocorrelations_are_zero(cal_ms_factory, bins):
    """A column created by addmodel has zero autocorrelations, not garbage"""
    ms_path, _ = cal_ms_factory()
    run(bins.addmodel, addmodel_args(ms_path, datacolumn="NEW_MODEL", mode="c"))

    predicted = msgen.get_column(ms_path, "NEW_MODEL")
    ant1, ant2 = msgen.antennas(ms_path)
    np.testing.assert_array_equal(predicted[ant1 == ant2], 0)


@pytest.mark.parametrize(("datacolumn", "mode"), [("DATA", "s"), ("NEW_MODEL", "c")])
def test_addmodel_thread_count_does_not_change_result(
    cal_ms_factory, bins, datacolumn, mode
):
    """-j changes only how many threads predict, not the values written"""
    outputs = []
    for threads in ("1", "3"):
        ms_path, _ = cal_ms_factory()
        run(
            bins.addmodel,
            addmodel_args(
                ms_path, datacolumn=datacolumn, mode=mode, extra=["-j", threads]
            ),
        )
        outputs.append(msgen.get_column(ms_path, datacolumn))

    np.testing.assert_array_equal(outputs[0], outputs[1])


def test_addmodel_new_column_has_its_own_storage_manager(cal_ms_factory, bins):
    """A new column is tiled on its own rather than joining another storage manager"""
    ms_path, _ = cal_ms_factory()
    run(bins.addmodel, addmodel_args(ms_path, datacolumn="NEW_MODEL", mode="c"))

    with table(str(ms_path), ack=False) as tab:
        managers = [
            dm for dm in tab.getdminfo().values() if "NEW_MODEL" in dm["COLUMNS"]
        ]
    assert len(managers) == 1
    assert managers[0]["TYPE"] == "TiledShapeStMan"
    assert managers[0]["COLUMNS"] == ["NEW_MODEL"]


def test_addmodel_noise(cal_ms_factory, bins):
    """-n adds Gaussian noise of the given sigma to the cross-correlations only"""
    ms_path, _ = cal_ms_factory()
    model = msgen.get_column(ms_path, "MODEL_DATA")
    ant1, ant2 = msgen.antennas(ms_path)
    cross = ant1 != ant2
    sigma = 0.5

    run(
        bins.addmodel,
        addmodel_args(
            ms_path, datacolumn="NEW_MODEL", mode="c", extra=["-n", str(sigma)]
        ),
    )
    noisy = msgen.get_column(ms_path, "NEW_MODEL")

    noise = (noisy[cross] - model[cross]).astype(np.complex128)
    for part in (noise.real, noise.imag):
        assert abs(np.std(part) / sigma - 1) < 0.02
        assert abs(np.mean(part)) < 0.01 * sigma
    np.testing.assert_array_equal(noisy[~cross], 0)
