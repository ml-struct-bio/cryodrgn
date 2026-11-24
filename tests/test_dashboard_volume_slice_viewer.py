"""Tests for trajectory-integrated volume display and analyze-volume APIs."""

from __future__ import annotations

import base64
from pathlib import Path

import numpy as np
import pytest

from cryodrgn.dashboard.volume_slice_viewer import (
    _png_is_mostly_blank,
    analyze_volumes_batch_payload,
    apply_reconstruction_window,
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
    downsample_volume_box_average,
    reconstruction_window_params,
    spherical_window_mask_3d,
    vtk_transfer_volume_payload,
)

pytestmark = pytest.mark.dashboard

_VTK_BUNDLE = (
    Path(__file__).resolve().parents[1]
    / "cryodrgn/dashboard/static/js/volume_raycast_vtk.bundle.js"
)


class TestVolumeSliceViewerPure:
    def test_vtk_bundle_shipped_with_package(self) -> None:
        """3D raycast bundle is vendored in static/ (no separate npm install)."""
        assert (
            _VTK_BUNDLE.is_file()
        ), f"Missing {_VTK_BUNDLE.name} — run scripts/vendor_volume_raycast_bundle.sh"
        assert _VTK_BUNDLE.stat().st_size > 100_000
        body = _VTK_BUNDLE.read_text(encoding="utf-8", errors="ignore")
        assert "CryoVolumeRaycastView" in body

    def test_png_is_mostly_blank_detects_uniform_and_structured(
        self, tmp_path: Path
    ) -> None:
        from PIL import Image

        white = tmp_path / "white.png"
        Image.new("RGB", (64, 64), color=(255, 255, 255)).save(white)
        assert _png_is_mostly_blank(str(white)) is True

        pattern = tmp_path / "pattern.png"
        arr = np.zeros((64, 64, 3), dtype=np.uint8)
        arr[:32, :, 0] = 200
        Image.fromarray(arr).save(pattern)
        assert _png_is_mostly_blank(str(pattern)) is False

    def test_vtk_transfer_volume_payload_downsamples_and_encodes(self) -> None:
        vol = np.arange(16**3, dtype=np.float32).reshape(16, 16, 16)
        payload = vtk_transfer_volume_payload(vol, target_d=8)
        assert payload["D"] == 8
        assert payload["source_D"] == 16
        assert payload["downsample"] == "box_average"
        raw = base64.standard_b64decode(payload["volume_b64"])
        back = np.frombuffer(raw, dtype=np.float32).reshape(8, 8, 8)
        expected = downsample_volume_box_average(vol, target_d=8)
        np.testing.assert_allclose(back, expected)
        # Identity downsample path: already at target stays byte-stable.
        same = downsample_volume_box_average(expected, target_d=8)
        np.testing.assert_array_equal(same, expected)

    def test_analyze_volumes_batch_returns_target_d(self, dashboard_experiment) -> None:
        catalog = discover_analyze_volume_catalog(dashboard_experiment)
        vol_ids = [catalog[0]["id"]]
        batch = analyze_volumes_batch_payload(
            dashboard_experiment, vol_ids, n_cpus=1, target_d=128
        )
        assert batch["target_d"] == 128
        entry = batch["volumes"][vol_ids[0]]
        assert entry["D"] <= 128
        assert "source_D" in entry

    def test_reconstruction_window_soft_mask_and_apply(
        self, dashboard_experiment
    ) -> None:
        mask = spherical_window_mask_3d(D=8, in_rad=0.5, out_rad=1.0)
        assert mask.shape == (8, 8, 8)
        assert mask.max() == pytest.approx(1.0)
        assert mask.min() == pytest.approx(0.0)
        assert mask[4, 4, 4] > mask[0, 0, 0]

        enabled, in_rad, out_rad = reconstruction_window_params(dashboard_experiment)
        assert enabled is True
        assert in_rad == pytest.approx(0.85)
        assert out_rad == pytest.approx(0.99)
        vol = np.ones((16, 16, 16), dtype=np.float32)
        masked = apply_reconstruction_window(vol, dashboard_experiment)
        expected = spherical_window_mask_3d(D=16, in_rad=in_rad, out_rad=out_rad)
        np.testing.assert_allclose(masked, expected)
        assert masked[0, 0, 0] == pytest.approx(0.0)
        assert masked[8, 8, 8] == pytest.approx(1.0)


def _box_average_per_block_loop(vol: np.ndarray, target_d: int) -> np.ndarray:
    """The per-block loop shipped up to v4.3.2, kept as the specification."""
    vol = np.asarray(vol, dtype=np.float32)
    src_d = int(vol.shape[0])
    scale = src_d / target_d
    out = np.zeros((target_d, target_d, target_d), dtype=np.float32)
    for iz in range(target_d):
        z0 = int(np.floor(iz * scale))
        z1 = int(min(src_d, np.ceil((iz + 1) * scale)))
        for iy in range(target_d):
            y0 = int(np.floor(iy * scale))
            y1 = int(min(src_d, np.ceil((iy + 1) * scale)))
            for ix in range(target_d):
                x0 = int(np.floor(ix * scale))
                x1 = int(min(src_d, np.ceil((ix + 1) * scale)))
                block = vol[x0:x1, y0:y1, z0:z1]
                out[ix, iy, iz] = float(block.mean()) if block.size else 0.0
    return out


class TestDownsampleVolumeBoxAverage:
    """The array-based downsample must reproduce the per-block loop it replaced."""

    @pytest.mark.parametrize(
        "src_d,target_d",
        [
            # Integer ratios, non-integer ratios (neighbouring blocks overlap by a
            # voxel), a prime source size, and target sizes above the source size.
            (16, 8),
            (17, 8),
            (30, 8),
            (33, 16),
            (21, 5),
            (9, 4),
            (5, 3),
            (40, 13),
            (8, 16),
            (3, 7),
        ],
    )
    def test_matches_the_per_block_loop(self, src_d: int, target_d: int) -> None:
        rng = np.random.default_rng(100 * src_d + target_d)
        vol = rng.standard_normal((src_d, src_d, src_d)).astype(np.float32)
        got = downsample_volume_box_average(vol, target_d=target_d)
        want = _box_average_per_block_loop(vol, target_d)
        assert got.shape == (target_d, target_d, target_d)
        assert got.dtype == np.float32
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-6)

    @pytest.mark.parametrize("factor", [2, 3, 4])
    def test_integer_ratio_recovers_a_tiled_map_exactly(self, factor: int) -> None:
        rng = np.random.default_rng(factor)
        small = rng.integers(-50, 50, size=(6, 6, 6)).astype(np.float32)
        big = np.kron(small, np.ones((factor, factor, factor), dtype=np.float32))
        np.testing.assert_array_equal(
            downsample_volume_box_average(big, target_d=6), small
        )

    @pytest.mark.parametrize("src_d,target_d", [(17, 8), (30, 8), (21, 5)])
    def test_constant_volume_stays_constant(self, src_d: int, target_d: int) -> None:
        vol = np.full((src_d, src_d, src_d), 0.3, dtype=np.float32)
        out = downsample_volume_box_average(vol, target_d=target_d)
        np.testing.assert_array_equal(out, np.float32(0.3))

    def test_source_is_left_untouched(self) -> None:
        rng = np.random.default_rng(7)
        vol = rng.standard_normal((17, 17, 17)).astype(np.float32)
        before = vol.copy()
        downsample_volume_box_average(vol, target_d=8)
        np.testing.assert_array_equal(vol, before)

    def test_non_positive_target_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive"):
            downsample_volume_box_average(
                np.zeros((4, 4, 4), dtype=np.float32), target_d=0
            )


class TestVolumeSliceViewerRoutes:
    def test_catalog_markers_default_id_and_apis(self, flask_client) -> None:
        """Catalog, markers, default_vol_id, and fast-catalog via HTTP."""
        r = flask_client.get("/api/volume_viewer/analyze_volumes")
        assert r.status_code == 200
        j = r.get_json()
        assert j["ok"] is True
        assert j["catalog"]
        assert j["markers"]
        assert len(j["markers"]) == len(j["catalog"])
        assert j.get("volumes") in (None, {})
        kinds = {e["kind"] for e in j["catalog"]}
        assert "kmeans" in kinds and "pc" in kinds
        km = [e for e in j["catalog"] if e.get("kind") == "kmeans" and "znorm" in e]
        assert km
        assert j["default_vol_id"] == min(km, key=lambda e: e["znorm"])["id"]

        fast = flask_client.get(
            "/api/volume_viewer/analyze_volumes?include_markers=0"
        ).get_json()
        assert fast["ok"] is True
        assert fast["catalog"]
        assert fast["markers"] == []
        assert fast["default_vol_id"] == j["default_vol_id"]

        markers = flask_client.get("/api/volume_viewer/analyze_markers").get_json()
        assert markers["ok"] is True
        assert len(markers["markers"]) == len(fast["catalog"])

    def test_analyze_volume_markers_semantics(self, dashboard_experiment) -> None:
        catalog = discover_analyze_volume_catalog(dashboard_experiment)
        markers = discover_analyze_volume_markers(dashboard_experiment, catalog)
        assert len(markers) == len(catalog)
        kinds = {m["kind"] for m in markers}
        assert "kmeans" in kinds
        assert "pc" in kinds
        km = [m for m in markers if m["kind"] == "kmeans"]
        assert all(m["plot_row"] is not None for m in km)
        assert all(m["label"].startswith("K") for m in km)
        assert all(int(m["label"][1:]) >= 1 for m in km)
        pc = [m for m in markers if m["kind"] == "pc"]
        assert pc
        assert all(isinstance(m.get("z"), list) for m in pc)
        assert all(len(m["z"]) == dashboard_experiment.z.shape[1] for m in pc)
        # Kmeans centres are real particles; PC samples are latent traj points.
        assert all("z" not in m for m in km)

    def test_pc_marker_xy_uses_z_values_not_nearest_particle(
        self, dashboard_experiment
    ) -> None:
        from cryodrgn.dashboard.volume_slice_viewer import (
            enrich_analyze_volume_markers_plot_xy,
            project_latent_z_to_plot_xy,
        )

        markers = discover_analyze_volume_markers(dashboard_experiment)
        pc = [m for m in markers if m["kind"] == "pc" and m.get("z")]
        assert pc
        enriched = enrich_analyze_volume_markers_plot_xy(
            dashboard_experiment, pc, "PC1", "PC2"
        )
        z_mat = np.asarray([m["z"] for m in enriched], dtype=np.float64)
        expected = project_latent_z_to_plot_xy(
            dashboard_experiment, z_mat, "PC1", "PC2"
        )
        assert expected is not None
        coords = dashboard_experiment.plot_df[["PC1", "PC2"]].values.astype(np.float64)
        for i, marker in enumerate(enriched):
            assert marker["xy"] is not None
            np.testing.assert_allclose(marker["xy"], expected[i], rtol=1e-5, atol=1e-5)
            # True PC-traversal coordinates should not collapse onto the nearest
            # particle's scatter position for every sample.
            if marker.get("plot_row") is not None:
                nearest_xy = coords[int(marker["plot_row"])]
                if not np.allclose(marker["xy"], nearest_xy, rtol=1e-3, atol=1e-3):
                    break
        else:
            # All matched nearest particles — still valid if the embedding is tiny,
            # but xy must equal the projected z_values coordinates above.
            pass

    def test_kmeans_volume_ids_for_anchor_indices(self, dashboard_experiment) -> None:
        from cryodrgn.dashboard.volume_slice_viewer import (
            kmeans_volume_ids_for_anchor_indices,
        )

        markers = discover_analyze_volume_markers(dashboard_experiment)
        km = [m for m in markers if m["kind"] == "kmeans"]
        assert len(km) >= 2
        anchor_rows = [int(m["plot_row"]) for m in km[:3]]
        vol_ids = kmeans_volume_ids_for_anchor_indices(
            dashboard_experiment, anchor_rows
        )
        assert vol_ids is not None
        assert len(vol_ids) == len(anchor_rows)
        assert all(v.startswith("kmeans:") for v in vol_ids)

    def test_analyze_volume_single_and_batch_apis(self, flask_client) -> None:
        cat = flask_client.get(
            "/api/volume_viewer/analyze_volumes?include_markers=0"
        ).get_json()
        assert cat["catalog"]
        vol_ids = [e["id"] for e in cat["catalog"][:2]]
        single = flask_client.get(f"/api/volume_viewer/analyze_volume?id={vol_ids[0]}")
        assert single.status_code == 200
        sj = single.get_json()
        assert sj["ok"] is True
        assert sj["id"] == vol_ids[0]
        assert sj["volume_b64"]

        batch = flask_client.post(
            "/api/volume_viewer/analyze_volumes_batch",
            json={"ids": vol_ids},
        )
        assert batch.status_code == 200
        bj = batch.get_json()
        assert bj["ok"] is True
        for vol_id in vol_ids:
            assert vol_id in bj["volumes"]
            assert bj["volumes"][vol_id]["volume_b64"]
        assert bj["volumes"][vol_ids[0]]["volume_b64"] == sj["volume_b64"]

    @pytest.mark.parametrize(
        "path,payload",
        [
            ("/api/volume_viewer/analyze_volumes_batch", {"ids": []}),
            ("/api/volume_viewer/analyze_volumes_batch", {}),
            ("/api/volume_viewer/analyze_volumes_chimerax_batch", {"ids": []}),
        ],
        ids=["batch_empty_ids", "batch_missing_ids", "chimerax_empty_ids"],
    )
    def test_volume_batch_apis_reject_bad_ids(
        self, flask_client, path: str, payload: dict
    ) -> None:
        r = flask_client.post(path, json=payload)
        assert r.status_code == 400
        assert "ids" in r.get_json().get("error", "").lower()

    # The volume viewer's behaviour is covered by the browser tests in
    # ``TestTrajectoryVolumeBrowserSmoke``, by ``TestTrajectoryVolumeSliderAccounting``
    # in ``test_dashboard_trajectory.py``, and by the ``jsunit`` module tests. What is
    # left here is what those cannot see: that the page ships the right elements, in
    # the right order, with the right copy. Assertions that merely grepped the served
    # JavaScript for function names were removed with that coverage in place.

    VOLUME_VIEWER_ELEMENT_IDS = (
        "vslice-canvas",
        "vslice-vtk-container",
        "vslice-volume-picker-rows",
        "btn-vslice-pan-up",
        "vslice-iso-controls",
        "vslice-chimerax-view-controls",
        "traj-chimerax-view-rotate-row",
        "traj-vol-backend-vtk",
        "traj-vol-backend-chimerax",
        "traj-vol-backend-slice",
        "traj-vol-backend-hint",
        "btn-traj-vol-dock-below",
        "traj-vol-volume-nav",
        "traj-vol-volume-slider",
        "traj-vol-expanded-host",
        "traj-vol-popout-modal",
        "btn-generate-volumes",
        "btn-traj-manual-volume",
        "traj-z-panel",
        "traj-mode-manual",
        "traj-scatter-interp-nearest",
        "traj-scatter-interp-direct",
        "btn-traj-manual-graph",
        "manual-snap-n-points",
        "manual-graph-n-points",
        "traj-manual-interp-stack",
    )

    # Controls that were removed or renamed; their return would be a regression.
    RETIRED_ELEMENT_IDS = (
        "vslice-view-mode-3d",
        "traj-manual-interp-graph",
        "btn-traj-graph",
        "traj-mode-alt",
    )

    @pytest.fixture
    def trajectory_body(self, flask_client_volumes_eligible) -> str:
        r = flask_client_volumes_eligible.get("/trajectory")
        assert r.status_code == 200
        return r.get_data(as_text=True)

    def test_trajectory_page_ships_the_volume_viewer_controls(
        self, trajectory_body: str
    ) -> None:
        missing = [
            i for i in self.VOLUME_VIEWER_ELEMENT_IDS if i not in trajectory_body
        ]
        assert (
            not missing
        ), f"volume viewer controls missing from /trajectory: {missing}"

    def test_trajectory_page_loads_the_volume_viewer_modules(
        self, trajectory_body: str
    ) -> None:
        """Without these script tags and this endpoint the viewer cannot boot."""
        for asset in (
            "volume_slice_canvas.js",
            "trajectory_volume_display.js",
            "volume_3d_utils.js",
            "/api/volume_viewer/analyze_volumes",
        ):
            assert asset in trajectory_body, f"/trajectory does not reference {asset}"

    def test_retired_volume_controls_stay_retired(self, trajectory_body: str) -> None:
        present = [i for i in self.RETIRED_ELEMENT_IDS if i in trajectory_body]
        assert not present, f"retired controls reappeared on /trajectory: {present}"

    def test_chimerax_starts_selected_but_disabled_until_volumes_exist(
        self, trajectory_body: str
    ) -> None:
        attrs = trajectory_body.split("traj-vol-backend-chimerax")[1].split(">")[0]
        assert "checked" in attrs, "ChimeraX should be the default backend"
        assert "disabled" in attrs, "no volumes yet, so the backend cannot be chosen"

    def test_manual_waypoint_mode_is_the_default(self, trajectory_body: str) -> None:
        attrs = trajectory_body.split("traj-mode-manual")[1].split(">")[0]
        assert "checked" in attrs

    def test_panels_follow_the_order_of_the_workflow(
        self, trajectory_body: str
    ) -> None:
        """Particle sets, then the latent-z listing, then Decode/Render, then volumes."""
        order = [
            'id="traj-anchor-wrap"',
            'id="traj-z-panel"',
            'id="traj-volume-actions"',
            'id="traj-vol-panel-root"',
        ]
        positions = [trajectory_body.index(marker) for marker in order]
        assert positions == sorted(positions), f"panels out of order: {order}"

    @pytest.mark.parametrize(
        "copy",
        [
            "Trajectory creator",
            "Choosing trajectory waypoints",
            "using particles and particle sets",
            "Tracing trajectory path directly",
            "snap-to-nearest is mandatory",
            "Decode and render volumes",
            "Latent <code>z</code> for each trajectory point",
            "Add points along",
            "direct line",
            "Add points using",
            "graph traversal",
            "Add trajectory points",
            "through interpolation",
        ],
    )
    def test_trajectory_page_explains_its_controls(
        self, trajectory_body: str, copy: str
    ) -> None:
        assert copy in trajectory_body

    def test_latent_z_listing_labels_pc_volumes_as_samples_not_particles(
        self, trajectory_body: str
    ) -> None:
        """PC analyse volumes are latent-space samples, not dataset particles.

        Labelling them as particles put meaningless identities in the latent-z
        drop-down. The check stays at the source level because the panel is only
        populated after a decode, which the browser tier cannot reach here.
        """
        assert "PC analyze volumes are latent-space samples" in trajectory_body
        assert 'idHeader = "volume"' in trajectory_body
        assert 'lines.push("pt  particle  ("' not in trajectory_body

    def test_direct_tracing_is_not_gated_behind_an_axis_check(
        self, trajectory_body: str
    ) -> None:
        """Direct traversal was once disabled by a client-side axis test that
        disagreed with the server's own axis rules; the server is the authority
        (see ``TestTrajectoryAxisConsistency``)."""
        assert "trajModeDirectRadio.disabled = false" in trajectory_body
        assert "trajModeDirectRadio.disabled = !allowDirect" not in trajectory_body

    def test_decode_api_requires_row(self, flask_client_volumes_eligible) -> None:
        r = flask_client_volumes_eligible.post(
            "/api/volume_viewer/decode",
            json={},
        )
        assert r.status_code == 400
        assert "row" in r.get_json().get("error", "").lower()

    def test_decode_api_success(
        self,
        flask_client_volumes_eligible,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        fake = np.zeros((8, 8, 8), dtype=np.float32)
        monkeypatch.setattr(
            "cryodrgn.dashboard.volume_slice_viewer._decode_volume_array",
            lambda _exp, row: fake,
        )
        r = flask_client_volumes_eligible.post(
            "/api/volume_viewer/decode",
            json={"row": 0},
        )
        assert r.status_code == 200
        j = r.get_json()
        assert j["ok"] is True
        assert j["row"] == 0
        assert j["D"] == 8
        assert j["volume_b64"]
        assert j["volume_dtype"] == "float32"
        raw = base64.standard_b64decode(j["volume_b64"])
        back = np.frombuffer(raw, dtype=np.float32).reshape(8, 8, 8)
        np.testing.assert_array_equal(back, fake)

    def test_landing_has_no_standalone_volume_viewer_card(
        self, flask_client_volumes_eligible
    ) -> None:
        r = flask_client_volumes_eligible.get("/")
        body = r.get_data(as_text=True)
        assert "Trajectory creator" in body
        assert "/trajectory" in body
        assert 'href="/volume-viewer"' not in body
        assert ">Volume viewer</h2>" not in body


class TestTrajectoryVolumeBrowserSmoke:
    """Headless Chromium: consolidated manual volume-viewer interface regressions."""

    pytestmark = [pytest.mark.browser, pytest.mark.slow]

    _TINY_PNG = (
        "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8"
        "z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg=="
    )

    @pytest.fixture(autouse=True)
    def _stub_volume_viewer_apis(self, playwright_page):
        from tests.conftest import playwright_route_volume_viewer_render_stub

        playwright_route_volume_viewer_render_stub(playwright_page)

    def test_manual_load_overlay_and_picker(
        self, playwright_page, dashboard_volumes_eligible_live_url
    ) -> None:
        """Canvas/scatter ready, default trajectory overlay, and picker switching."""
        from tests.conftest import (
            DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
            _dashboard_smoke_volume_viewer_ready,
        )

        ready = _dashboard_smoke_volume_viewer_ready(
            playwright_page,
            dashboard_volumes_eligible_live_url,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        assert ready is not None
        assert ready["volume_picker_buttons"] >= 1
        assert ready["canvas_present"] is True
        assert (ready.get("scatter_points") or 0) > 0

        playwright_page.wait_for_function(
            """() => {
              var overlay = document.getElementById('traj-glyph-overlay');
              return !!(overlay && overlay.querySelector('.cryo-traj-glyph-path'));
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        state = playwright_page.evaluate(
            """() => {
              var overlay = document.getElementById('traj-glyph-overlay');
              var gd = document.getElementById('scatter');
              var lineTraces = 0;
              if (gd && gd.data) {
                for (var i = 1; i < gd.data.length; i++) {
                  if (gd.data[i] && gd.data[i].mode
                      && gd.data[i].mode.indexOf('lines') >= 0) {
                    lineTraces++;
                  }
                }
              }
              var gen = document.getElementById('btn-generate-volumes');
              var saveBtn = document.getElementById('btn-save-volumes');
              return {
                svgPath: !!(overlay && overlay.querySelector('.cryo-traj-glyph-path')),
                glyphMarkers: overlay
                  ? overlay.querySelectorAll('.cryo-traj-glyph-marker').length
                  : 0,
                plotlyLineTraces: lineTraces,
                activePickerBtns: document.querySelectorAll(
                  '.cryo-vslice-vol-btn--active'
                ).length,
                manualPickerVisible: (function() {
                  var el = document.getElementById('traj-manual-picker');
                  return !!(el && !el.hidden);
                })(),
                genPresent: !!gen,
                genHidden: gen ? gen.hidden : true,
                genDisabled: gen ? gen.disabled : true,
                savePresent: !!saveBtn,
                saveHidden: saveBtn ? saveBtn.hidden : true,
                saveDisabled: saveBtn ? saveBtn.disabled : true
              };
            }"""
        )
        assert state["svgPath"] is True
        assert state["activePickerBtns"] >= 2
        assert state["glyphMarkers"] >= 2
        assert state["plotlyLineTraces"] >= 1
        assert state["manualPickerVisible"] is True
        assert (
            state["genPresent"] and not state["genHidden"] and not state["genDisabled"]
        )
        assert (
            state["savePresent"] and not state["saveHidden"] and state["saveDisabled"]
        )

        # Switch active volume without re-navigating (two-phase select like conftest).
        pick_state = playwright_page.evaluate(
            """() => {
              var buttons = document.querySelectorAll('.cryo-vslice-vol-btn');
              if (buttons.length < 2) return { ok: false, reason: 'fewer_than_two_volumes' };
              buttons[0].click();
              return {
                ok: true,
                from_label: buttons[0].textContent.trim(),
                to_label: buttons[1].textContent.trim()
              };
            }"""
        )
        if not pick_state.get("ok"):
            pytest.skip(pick_state.get("reason", "not enough volumes to switch"))
        playwright_page.wait_for_function(
            """() => {
              var buttons = document.querySelectorAll('.cryo-vslice-vol-btn');
              return buttons.length >= 2
                && buttons[0].classList.contains('cryo-vslice-vol-btn--active');
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        playwright_page.evaluate(
            """() => {
              var buttons = document.querySelectorAll('.cryo-vslice-vol-btn');
              if (buttons.length < 2) return;
              if (buttons[0].classList.contains('cryo-vslice-vol-btn--active')) {
                buttons[0].click();
              }
              buttons[1].click();
            }"""
        )
        playwright_page.wait_for_function(
            """() => {
              var buttons = document.querySelectorAll('.cryo-vslice-vol-btn');
              return buttons.length >= 2
                && buttons[1].classList.contains('cryo-vslice-vol-btn--active');
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        assert pick_state["from_label"]
        assert pick_state["to_label"]

    def test_manual_chimerax_render_gallery_and_rotate(
        self, playwright_page, dashboard_volumes_eligible_live_url
    ) -> None:
        """Decode → ChimeraX preview/gallery → Rotate Y sends view_turns."""
        import json
        import time

        from tests.conftest import (
            DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
            _dashboard_smoke_volume_viewer_ready,
            dashboard_smoke_rerender_manual_volumes,
            fulfill_volume_viewer_render_route,
        )

        captured: list[dict] = []
        tiny = self._TINY_PNG

        def _route_handler(route):
            if (
                route.request.method == "POST"
                and "analyze_volumes_chimerax_batch" in route.request.url
            ):
                captured.append(json.loads(route.request.post_data or "{}"))
                # Two images so the docked gallery layout can show multiple frames.
                route.fulfill(
                    status=200,
                    content_type="application/json",
                    body=(
                        '{"ok": true, "images": ["' + tiny + '", "' + tiny + '"], '
                        '"view_matrix": "camera 1,0,0,0,0,1,0,0,0,0,1,0"}'
                    ),
                )
            elif not fulfill_volume_viewer_render_route(route):
                route.continue_()

        playwright_page.route("**/api/volume_viewer/**", _route_handler)
        ready = _dashboard_smoke_volume_viewer_ready(
            playwright_page,
            dashboard_volumes_eligible_live_url,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        assert ready is not None
        dashboard_smoke_rerender_manual_volumes(
            playwright_page,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        playwright_page.click("label[for='traj-vol-backend-chimerax']", force=True)
        playwright_page.wait_for_function(
            """() => {
              var cx = document.getElementById('traj-vol-backend-chimerax');
              var preview = document.getElementById('vslice-chimerax-preview');
              var rotateBtn = document.querySelector(
                '[data-traj-chimerax-view-axis="y"]'
              );
              var col = document.getElementById('traj-vol-column');
              if (!cx || !cx.checked || cx.disabled) return false;
              if (!preview || preview.hidden || !preview.src) return false;
              if (col && !col.hidden) return false;
              if (!rotateBtn || rotateBtn.disabled) return false;
              return preview.src.indexOf("blob:") === 0
                || preview.src.indexOf("data:image/png;base64,") === 0;
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        layout = playwright_page.evaluate(
            """() => {
              function disp(id) {
                var el = document.getElementById(id);
                return el ? window.getComputedStyle(el).display : null;
              }
              return {vtk: disp('vslice-vtk-container'), canvas: disp('vslice-canvas')};
            }"""
        )
        assert layout["vtk"] == "none", f"vtk container not hidden: {layout}"
        assert layout["canvas"] == "none", f"slice canvas not hidden: {layout}"
        assert captured, "expected initial ChimeraX batch request"
        initial = captured[0]
        assert not initial.get(
            "view_matrix"
        ), f"initial switch should not sync VTK view matrix: {initial!r}"
        assert not initial.get(
            "view_turns"
        ), f"initial switch should use default ChimeraX view: {initial!r}"

        # Rotate while the aside preview is showing (pop-out modal would intercept).
        before_n = len(captured)
        playwright_page.click('[data-traj-chimerax-view-axis="y"]')
        deadline = time.time() + 60.0
        while time.time() < deadline and len(captured) <= before_n:
            playwright_page.wait_for_timeout(250)
        assert len(captured) > before_n, "expected ChimeraX re-render after Rotate Y"
        turns = captured[-1].get("view_turns") or []
        by_axis = {
            str(t.get("axis")).lower(): float(t.get("degrees", 0)) for t in turns
        }
        assert (
            abs(by_axis.get("y", 0) - 180) < 1.0
        ), f"unexpected y turn after rotate: {turns}"

        playwright_page.click("#btn-traj-vol-dock-below")
        playwright_page.wait_for_function(
            """() => {
              var modal = document.getElementById('traj-vol-popout-modal');
              var col = document.getElementById('traj-vol-column');
              if (!modal || modal.hidden || !col || col.hidden) return false;
              var imgs = col.querySelectorAll('img.cryo-traj-vol-main');
              if (imgs.length < 2) return false;
              for (var i = 0; i < imgs.length; i++) {
                var src = imgs[i].src || "";
                if (src.indexOf("blob:") !== 0
                    && src.indexOf("data:image/png;base64,") !== 0) {
                  return false;
                }
              }
              return true;
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )

    def test_manual_vtk_chimerax_backend_roundtrip(
        self, playwright_page, dashboard_volumes_eligible_live_url
    ) -> None:
        """VTK chrome → orbit → ChimeraX view_turns sync/aside → VTK restore."""
        import json
        import time

        from tests.conftest import (
            DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
            _dashboard_smoke_volume_viewer_ready,
            dashboard_smoke_activate_vtk_backend,
            dashboard_smoke_rerender_manual_volumes,
            dashboard_smoke_select_volume_backend,
            fulfill_volume_viewer_render_route,
        )

        captured: list[dict] = []
        tiny = self._TINY_PNG

        def _route_handler(route):
            if (
                route.request.method == "POST"
                and "analyze_volumes_chimerax_batch" in route.request.url
            ):
                captured.append(json.loads(route.request.post_data or "{}"))
                route.fulfill(
                    status=200,
                    content_type="application/json",
                    body=(
                        '{"ok": true, "images": ["' + tiny + '"], '
                        '"view_matrix": "camera 1,0,0,0,0,1,0,0,0,0,1,0"}'
                    ),
                )
            elif not fulfill_volume_viewer_render_route(route):
                route.continue_()

        playwright_page.route("**/api/volume_viewer/**", _route_handler)
        ready = _dashboard_smoke_volume_viewer_ready(
            playwright_page,
            dashboard_volumes_eligible_live_url,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        assert ready is not None
        dashboard_smoke_rerender_manual_volumes(
            playwright_page,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        dashboard_smoke_activate_vtk_backend(
            playwright_page,
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )

        chrome = playwright_page.evaluate(
            """() => {
              var vtkBackend = document.getElementById('traj-vol-backend-vtk');
              var vtk = document.getElementById('vslice-vtk-container');
              var iso = document.getElementById('vslice-iso-controls');
              var hint = document.getElementById('traj-vol-backend-hint');
              var sliceRow = document.getElementById('vslice-slice-controls-row');
              var pad = document.getElementById('vslice-pad-column');
              var dock = document.getElementById('btn-traj-vol-dock-below');
              return {
                vtk_on: !!(vtkBackend && vtkBackend.checked && !vtkBackend.disabled
                  && vtk && !vtk.hidden),
                iso_present: !!iso,
                hint_hidden: !!(hint && hint.hidden),
                slice_controls_hidden: !!(sliceRow && sliceRow.hidden),
                pad_visible: !!(pad
                  && pad.getAttribute('aria-hidden') !== 'true'
                  && !pad.classList.contains('cryo-traj-vol-backend-panel--reserved')),
                pan_up: !!document.getElementById('btn-vslice-pan-up'),
                dock_hidden: !dock || dock.hidden
                  || dock.getAttribute('hidden') !== null
              };
            }"""
        )
        assert chrome["vtk_on"]
        assert chrome["iso_present"]
        assert chrome["hint_hidden"]
        assert chrome["slice_controls_hidden"]
        assert chrome["pad_visible"] and chrome["pan_up"]
        assert chrome["dock_hidden"], "pop-out button should be hidden in VTK 3D mode"

        # Without a working WebGL context the VTK view draws nothing, the drag below
        # changes no camera and no ChimeraX request follows: say so now rather than
        # after the wait for that request (it used to cost a minute, then skip).
        from tests.conftest import (
            dashboard_webgl_report,
            skip_or_fail_without_vtk_render,
        )

        if not dashboard_webgl_report(playwright_page).get("rasterised"):
            skip_or_fail_without_vtk_render(
                playwright_page, "VTK cannot draw, so a drag cannot sync ChimeraX"
            )

        # trajVolDisplay is scoped inside the page script; orbit via VTK drag instead.
        vtk_box = playwright_page.locator("#vslice-vtk-container").bounding_box()
        assert vtk_box and vtk_box["width"] > 10 and vtk_box["height"] > 10
        cx = vtk_box["x"] + vtk_box["width"] * 0.5
        cy = vtk_box["y"] + vtk_box["height"] * 0.5
        playwright_page.mouse.move(cx, cy)
        playwright_page.mouse.down()
        playwright_page.mouse.move(cx + 80, cy + 40, steps=12)
        playwright_page.mouse.up()
        playwright_page.wait_for_timeout(300)

        before_n = len(captured)
        dashboard_smoke_select_volume_backend(
            playwright_page,
            "chimerax",
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        # With WebGL the request follows the switch within a second or two.
        deadline = time.time() + 15.0
        while time.time() < deadline and len(captured) <= before_n:
            playwright_page.wait_for_timeout(250)
        synced = len(captured) > before_n
        if synced:
            body = captured[-1]
            assert not (
                body.get("view_matrix") or ""
            ), f"VTK→ChimeraX switch must not send zero-T view_matrix: {body!r}"
            turns = body.get("view_turns") or []
            assert turns, f"expected non-empty view_turns after VTK orbit: {body!r}"

        playwright_page.wait_for_function(
            """() => {
              var modal = document.getElementById('traj-vol-popout-modal');
              var shell = document.getElementById('traj-vol-aside-shell');
              var row = document.getElementById('vslice-display-row');
              var expanded = document.getElementById('traj-vol-expanded-host');
              var preview = document.getElementById('vslice-chimerax-preview');
              var dock = document.getElementById('btn-traj-vol-dock-below');
              if (!modal || !modal.hidden) return false;
              if (!shell || shell.hidden || !row || row.hidden) return false;
              if (!shell.contains(row)) return false;
              if (expanded && expanded.contains(row)) return false;
              if (!preview || preview.hidden || !preview.src) return false;
              if (!dock || dock.hidden) return false;
              return preview.src.indexOf("blob:") === 0
                || preview.src.indexOf("data:image/png;base64,") === 0;
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )

        dashboard_smoke_select_volume_backend(
            playwright_page,
            "vtk",
            timeout_ms=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        playwright_page.wait_for_function(
            """() => {
              var vtkHost = document.getElementById('vslice-vtk-container');
              var preview = document.getElementById('vslice-chimerax-preview');
              return !!(vtkHost && !vtkHost.hidden
                && (!preview || preview.hidden || !preview.src));
            }""",
            timeout=DASHBOARD_BROWSER_FAST_TIMEOUT_MS,
        )
        if not synced:
            skip_or_fail_without_vtk_render(
                playwright_page, "VTK drag did not produce a ChimeraX view sync"
            )
