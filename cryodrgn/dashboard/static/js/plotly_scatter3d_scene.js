/**
 * Snapshot / restore Plotly ``scatter3d`` scene camera and axis ranges (orbit + zoom box).
 * Used when ``Plotly.react`` replaces trace data (e.g. colour covariate) without changing axes.
 */
(function(global) {
  "use strict";

  var PLOTLY = global.CryoPlotlyArrays;

  function snapHasCamera(snap) {
    if (!snap || !snap.camera || typeof snap.camera !== "object") return false;
    var eye = snap.camera.eye;
    return !!(eye && typeof eye === "object");
  }

  function snapHasAxisRanges(snap) {
    return !!(
      snap
      && (
        (snap.xrange && snap.xrange.length >= 2)
        || (snap.yrange && snap.yrange.length >= 2)
        || (snap.zrange && snap.zrange.length >= 2)
      )
    );
  }

  function getPinnedSnap(gd) {
    if (!gd) return null;
    var pin = gd._cryoLatent3dScenePin;
    return snapHasCamera(pin) ? pin : null;
  }

  function plotlyDefaultSceneCamera() {
    return {
      up: { x: 0, y: 0, z: 1 },
      center: { x: 0, y: 0, z: 0 },
      eye: { x: 1.25, y: 1.25, z: 1.25 },
    };
  }

  function normalizeSceneCamera(partial) {
    var d = plotlyDefaultSceneCamera();
    if (!partial || typeof partial !== "object") {
      return JSON.parse(JSON.stringify(d));
    }
    var up = partial.up && typeof partial.up === "object"
      ? { x: +partial.up.x, y: +partial.up.y, z: +partial.up.z }
      : d.up;
    var center = partial.center && typeof partial.center === "object"
      ? { x: +partial.center.x, y: +partial.center.y, z: +partial.center.z }
      : d.center;
    var eye = partial.eye && typeof partial.eye === "object"
      ? { x: +partial.eye.x, y: +partial.eye.y, z: +partial.eye.z }
      : d.eye;
    return { up: up, center: center, eye: eye };
  }

  function cloneSnap(snap) {
    if (!snapHasCamera(snap)) return null;
    var out = {
      camera: JSON.parse(JSON.stringify(normalizeSceneCamera(snap.camera))),
      xrange: snap.xrange ? snap.xrange.slice() : snap.xrange,
      yrange: snap.yrange ? snap.yrange.slice() : snap.yrange,
      zrange: snap.zrange ? snap.zrange.slice() : snap.zrange,
    };
    if (typeof snap._orbitGen === "number") out._orbitGen = snap._orbitGen;
    return out;
  }

  /** The orbit of ``snap`` without its axis limits (for a view carried over to other axes). */
  function cameraOnlySnap(snap) {
    if (!snapHasCamera(snap)) return null;
    var out = { camera: JSON.parse(JSON.stringify(normalizeSceneCamera(snap.camera))) };
    if (typeof snap._orbitGen === "number") out._orbitGen = snap._orbitGen;
    return out;
  }

  function setPinnedSnap(gd, snap) {
    if (!gd || !snapHasCamera(snap)) return;
    gd._cryoLatent3dScenePin = cloneSnap(snap);
  }

  function beginRestore(gd) {
    if (!gd) return;
    gd._cryoSceneRestoreDepth = (gd._cryoSceneRestoreDepth || 0) + 1;
  }

  function endRestore(gd) {
    if (!gd || !gd._cryoSceneRestoreDepth) return;
    gd._cryoSceneRestoreDepth--;
    if (gd._cryoSceneRestoreDepth < 0) gd._cryoSceneRestoreDepth = 0;
  }

  function isRestoring(gd) {
    return !!(gd && gd._cryoSceneRestoreDepth > 0);
  }

  function cameraEyeDiffers(a, b, eps) {
    eps = eps == null ? 1e-5 : eps;
    if (!a || !b || !a.camera || !b.camera) return true;
    var ae = a.camera.eye;
    var be = b.camera.eye;
    if (!ae || !be) return true;
    return (
      Math.abs((ae.x || 0) - (be.x || 0)) > eps
      || Math.abs((ae.y || 0) - (be.y || 0)) > eps
      || Math.abs((ae.z || 0) - (be.z || 0)) > eps
    );
  }

  /**
   * Active orbit lives on the WebGL scene during drag; ``_fullLayout.scene.camera`` can lag
   * until mouseup, so prefer ``scene._scene.getCamera()`` when available.
   */
  function resolveCameraFromGd(gd) {
    try {
      var scene = gd._fullLayout && gd._fullLayout.scene;
      if (!scene) return null;
      if (scene._scene && typeof scene._scene.getCamera === "function") {
        return JSON.parse(JSON.stringify(normalizeSceneCamera(scene._scene.getCamera())));
      }
      var camSrc = null;
      if (scene.camera && typeof scene.camera === "object") {
        camSrc = scene.camera;
      } else {
        try {
          var ls = gd.layout && gd.layout.scene && gd.layout.scene.camera;
          if (ls && typeof ls === "object") camSrc = ls;
        } catch (eCam) { /* ignore */ }
      }
      if (camSrc) {
        return JSON.parse(JSON.stringify(normalizeSceneCamera(camSrc)));
      }
    } catch (e) { /* ignore */ }
    return null;
  }

  var AXIS_INDEX = { xaxis: 0, yaxis: 1, zaxis: 2 };

  /**
   * True while the scene has lost its WebGL context. Plotly then skips every redraw until
   * the context comes back, so what the scene last drew (its limits included) may belong
   * to data that has since been replaced.
   */
  function sceneContextLost(fullScene) {
    try {
      var glplot = fullScene && fullScene._scene && fullScene._scene.glplot;
      return !!(glplot && glplot.contextLost);
    } catch (e) {
      return false;
    }
  }

  /**
   * Limits the WebGL scene currently shows along axis ``i`` (0, 1, 2), or ``null``.
   *
   * ``_fullLayout.scene.*axis.range`` holds an autorange result only between the draw that
   * computed it and the next time Plotly re-derives the layout (any relayout or resize);
   * after that it reads the placeholder ``[-1, 6]`` although nothing on screen changed.
   * The scene keeps its bounds in scaled units, and dividing by the scale gives back the
   * limits Plotly computed exactly.
   */
  function glSceneAxisRange(fullScene, i) {
    try {
      if (sceneContextLost(fullScene)) return null;
      var sc = fullScene && fullScene._scene;
      var bounds = sc && sc.glplot && sc.glplot.bounds;
      var scale = sc && sc.dataScale;
      if (!bounds || !scale || !(scale[i] > 0)) return null;
      var lo = bounds[0][i] / scale[i];
      var hi = bounds[1][i] / scale[i];
      if (isFinite(lo) && isFinite(hi) && hi > lo) return [lo, hi];
    } catch (e) { /* ignore */ }
    return null;
  }

  function snapshot(gd) {
    try {
      var scene = gd._fullLayout && gd._fullLayout.scene;
      if (!scene) return null;
      var snap = {};
      var cam = resolveCameraFromGd(gd);
      if (cam) {
        snap.camera = cam;
      }
      var layoutScene = null;
      try {
        layoutScene = gd.layout && gd.layout.scene;
      } catch (eLay) { /* ignore */ }
      function copyRange(axis, axisName) {
        if (axis) {
          if (axis.autorange !== false) {
            /* Plotly forgets an autorange result when it re-derives the layout; the
               scene itself still knows the limits it shows. With the WebGL context
               lost nothing reliable is left to read, and pinning a guess would outlive
               the loss, so the snapshot then carries no limits for this axis. */
            if (sceneContextLost(scene)) return null;
            var shown = glSceneAxisRange(scene, AXIS_INDEX[axisName]);
            if (shown) return shown;
          }
          if (axis.range && axis.range.length >= 2) {
            return [axis.range[0], axis.range[1]];
          }
          try {
            var rl = axis._rl;
            if (rl && rl.length >= 2) return [rl[0], rl[1]];
          } catch (e) { /* ignore */ }
        }
        try {
          var layAx = layoutScene && layoutScene[axisName];
          if (layAx && layAx.range && layAx.range.length >= 2) {
            return [layAx.range[0], layAx.range[1]];
          }
        } catch (e2) { /* ignore */ }
        return null;
      }
      snap.xrange = copyRange(scene.xaxis, "xaxis");
      snap.yrange = copyRange(scene.yaxis, "yaxis");
      snap.zrange = copyRange(scene.zaxis, "zaxis");
      trackUserInput(gd);
      snap._orbitGen = orbitGeneration(gd);
      return snap;
    } catch (e) {
      return null;
    }
  }

  function sceneRelayoutPatchFromSnap(snap) {
    if (!snap) return {};
    var patch = {};
    if (snap.camera) patch["scene.camera"] = snap.camera;
    if (snap.xrange) {
      patch["scene.xaxis.range"] = snap.xrange;
      patch["scene.xaxis.autorange"] = false;
    }
    if (snap.yrange) {
      patch["scene.yaxis.range"] = snap.yrange;
      patch["scene.yaxis.autorange"] = false;
    }
    if (snap.zrange) {
      patch["scene.zaxis.range"] = snap.zrange;
      patch["scene.zaxis.autorange"] = false;
    }
    return patch;
  }

  /**
   * Layout patch for ``Plotly.update`` alongside trace edits: **camera only**.
   * Applying ``scene.*axis.range`` without ``scene.camera`` in the same update can reset the
   * scatter3d orbit (often noticeable on the first volume selection after orbiting).
   */
  function sceneRelayoutPatchCameraOnly(snap) {
    if (!snap || !snap.camera || typeof snap.camera !== "object") return {};
    return { "scene.camera": snap.camera };
  }

  /* ---------------------------------------------------------------------------------------
   * The user's hand on the scene.
   *
   * The functions below re-apply a pinned view several times after a redraw. A pin is a
   * snapshot taken earlier, so once the user orbits it is out of date, and re-applying it
   * would jerk the scene back under the pointer. Two rules prevent that:
   *
   *  - nothing is restored while a mouse button (or finger) is down on the scene;
   *  - every snapshot remembers how many times the user had orbited when it was taken, and
   *    the camera of a snapshot older than the latest orbit is never applied.
   *
   * A click that leaves the camera where it was is not an orbit, so views pinned before a
   * click (or a double click, which Plotly answers by resetting the camera) stay valid.
   * ------------------------------------------------------------------------------------- */

  function liveSceneCamera(gd) {
    try {
      var sc = gd && gd._fullLayout && gd._fullLayout.scene && gd._fullLayout.scene._scene;
      if (sc && typeof sc.getCamera === "function") return normalizeSceneCamera(sc.getCamera());
    } catch (e) { /* ignore */ }
    return null;
  }

  /** Start noting orbit / zoom input on ``gd`` (safe to call repeatedly). */
  function trackUserInput(gd) {
    if (!gd || gd._cryoSceneInputTracked || typeof gd.addEventListener !== "function") return;
    gd._cryoSceneInputTracked = true;
    gd._cryoSceneOrbitGen = gd._cryoSceneOrbitGen || 0;
    gd._cryoSceneDragging = false;
    var cameraAtPress = null;
    gd.addEventListener("pointerdown", function() {
      gd._cryoSceneDragging = true;
      cameraAtPress = liveSceneCamera(gd);
    }, true);
    function endDrag() {
      if (!gd._cryoSceneDragging) return;
      gd._cryoSceneDragging = false;
      var cameraNow = liveSceneCamera(gd);
      if (cameraAtPress && cameraNow && !camerasMatch(cameraAtPress, cameraNow)) {
        gd._cryoSceneOrbitGen++;
      }
      cameraAtPress = null;
    }
    /* The button can be released outside the plot, so listen on the window as well. */
    ["pointerup", "pointercancel", "mouseup", "touchend"].forEach(function(type) {
      gd.addEventListener(type, endDrag, true);
      if (typeof window !== "undefined") window.addEventListener(type, endDrag, true);
    });
    if (typeof window !== "undefined") window.addEventListener("blur", endDrag);
    /* Scrolling zooms the scene. */
    gd.addEventListener("wheel", function() {
      gd._cryoSceneOrbitGen++;
    }, { capture: true, passive: true });
  }

  function userIsDragging(gd) {
    return !!(gd && gd._cryoSceneDragging);
  }

  /** How many times the user has orbited or zoomed ``gd``'s scene so far. */
  function orbitGeneration(gd) {
    return gd ? gd._cryoSceneOrbitGen || 0 : 0;
  }

  /** True when ``snap`` was taken before the user's latest orbit. */
  function snapIsStale(gd, snap) {
    return !!(snap && typeof snap._orbitGen === "number" && snap._orbitGen < orbitGeneration(gd));
  }

  /* ---------------------------------------------------------------------------------------
   * Skipping relayouts that change nothing.
   *
   * A relayout that touches ``scene.*axis.range`` or ``scene.dragmode`` makes Plotly rebuild
   * the whole scatter3d scene: every marker is re-triangulated and re-uploaded to the GPU
   * (about 4 kB per point, i.e. 350 MB and a few hundred milliseconds for 84k points). The
   * view-pinning code below re-applies the same camera and ranges many times after each
   * redraw to win races against late layout changes, so nearly all of those rebuilds were
   * for values the scene already had. Each patch is therefore pruned against the live scene
   * first; what is left is applied as before.
   * ------------------------------------------------------------------------------------- */

  function numbersClose(a, b) {
    a = +a;
    b = +b;
    if (!isFinite(a) || !isFinite(b)) return false;
    return Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(a), Math.abs(b));
  }

  function vectorsClose(a, b) {
    if (!a || !b || typeof a !== "object" || typeof b !== "object") return false;
    return numbersClose(a.x, b.x) && numbersClose(a.y, b.y) && numbersClose(a.z, b.z);
  }

  /** Same ``eye``, ``up`` and ``center`` (and projection, when both name one). */
  function camerasMatch(a, b) {
    if (!a || !b || typeof a !== "object" || typeof b !== "object") return false;
    if (!vectorsClose(a.eye, b.eye) || !vectorsClose(a.up, b.up) || !vectorsClose(a.center, b.center)) {
      return false;
    }
    var pa = a.projection && a.projection.type;
    var pb = b.projection && b.projection.type;
    return !(pa && pb && pa !== pb);
  }

  function rangesMatch(a, b) {
    return !!(a && b && a.length >= 2 && b.length >= 2 && numbersClose(a[0], b[0]) && numbersClose(a[1], b[1]));
  }

  function sceneContainers(gd) {
    var full = null;
    var user = null;
    var glCamera = null;
    try {
      full = (gd && gd._fullLayout && gd._fullLayout.scene) || null;
    } catch (e0) { /* ignore */ }
    try {
      user = (gd && gd.layout && gd.layout.scene) || null;
    } catch (e1) { /* ignore */ }
    try {
      if (full && full._scene && typeof full._scene.getCamera === "function") {
        glCamera = full._scene.getCamera();
      }
    } catch (e2) { /* ignore */ }
    return { full: full, user: user, glCamera: glCamera };
  }

  /**
   * True when the scene already shows ``camera``: on screen (the WebGL camera), in the layout
   * Plotly computed, and in the layout the page holds — a camera kept only on screen would
   * be lost at the next full redraw. A page layout without a camera stands for the default
   * one, which is then what the computed layout holds.
   */
  function sceneAlreadyHasCamera(gd, camera) {
    var c = sceneContainers(gd);
    if (!c.full || !c.glCamera || !c.full.camera) return false;
    if (!camerasMatch(c.glCamera, camera) || !camerasMatch(c.full.camera, camera)) return false;
    var userCamera = c.user && c.user.camera;
    return !userCamera || camerasMatch(userCamera, camera);
  }

  /**
   * True when axis ``axName`` is already fixed to ``range``, in the layout Plotly computed
   * and in the one the page holds. An axis that merely autoranged to the same limits does
   * not count: Plotly keeps an autorange result only until it next re-derives the layout
   * (any relayout or resize), after which the axis reads back a placeholder range, so
   * such an axis still has to be fixed (see ``pinAutorangedSceneAxes``).
   */
  function sceneAxisAlreadyHasRange(gd, axName, range) {
    var c = sceneContainers(gd);
    var ax = c.full && c.full[axName];
    var userAx = c.user && c.user[axName];
    return !!(
      ax && ax.autorange === false && rangesMatch(ax.range, range)
      && userAx && userAx.autorange === false && rangesMatch(userAx.range, range)
    );
  }

  /**
   * Fix the axes Plotly autoranged to the limits the scene shows, without a redraw.
   *
   * Plotly does not write an autorange result back to the page's layout, so the axis
   * would be autoranged again by every full redraw and, worse, reads back a placeholder
   * in between (see ``glSceneAxisRange``). Fixing the limits with ``Plotly.relayout``
   * would rebuild the whole scene for limits it already shows; this records them in both
   * layouts instead. Call it once the draw that autoranged has completed. Returns the
   * names of the axes that were fixed.
   */
  function pinAutorangedSceneAxes(gd) {
    var pinned = [];
    var c = sceneContainers(gd);
    if (!c.full || !gd || !gd.layout) return pinned;
    ["xaxis", "yaxis", "zaxis"].forEach(function(axName) {
      var ax = c.full[axName];
      if (!ax || ax.autorange === false) return;
      var r = glSceneAxisRange(c.full, AXIS_INDEX[axName]);
      if (!r) return;
      if (!gd.layout.scene || typeof gd.layout.scene !== "object") gd.layout.scene = {};
      var userAx = gd.layout.scene[axName];
      if (!userAx || typeof userAx !== "object") {
        userAx = gd.layout.scene[axName] = {};
      }
      userAx.range = [r[0], r[1]];
      userAx.autorange = false;
      ax.range = [r[0], r[1]];
      ax.autorange = false;
      pinned.push(axName);
    });
    return pinned;
  }

  function sceneHasNoSelectionToClear(gd) {
    var c = sceneContainers(gd);
    if (!c.full || c.full.dragmode !== "orbit") return false;
    if (c.user && c.user.dragmode !== undefined && c.user.dragmode !== "orbit") return false;
    var userSel = gd.layout && gd.layout.selections;
    var fullSel = gd._fullLayout && gd._fullLayout.selections;
    return !(userSel && userSel.length) && !(fullSel && fullSel.length);
  }

  /**
   * Remove from a scene relayout ``patch`` every entry the live scene already satisfies.
   * Returns a new object; an empty one means the relayout can be skipped altogether.
   */
  function pruneSceneRelayoutPatch(gd, patch) {
    var out = {};
    if (!patch || typeof patch !== "object") return out;
    Object.keys(patch).forEach(function(k) {
      out[k] = patch[k];
    });
    if (!gd || !gd._fullLayout || !gd._fullLayout.scene) return out;
    try {
      if (out["scene.camera"] && sceneAlreadyHasCamera(gd, out["scene.camera"])) {
        delete out["scene.camera"];
      }
      ["xaxis", "yaxis", "zaxis"].forEach(function(axName) {
        var rk = "scene." + axName + ".range";
        var ak = "scene." + axName + ".autorange";
        if (out[rk] && out[ak] === false && sceneAxisAlreadyHasRange(gd, axName, out[rk])) {
          delete out[rk];
          delete out[ak];
        }
      });
      var selectionOnly = out["scene.dragmode"] === "orbit"
        && Array.isArray(out.selections)
        && !out.selections.length;
      if (selectionOnly && sceneHasNoSelectionToClear(gd)) {
        delete out["scene.dragmode"];
        delete out.selections;
      }
    } catch (ePrune) {
      return patch;
    }
    return out;
  }

  /** ``Plotly.relayout`` of the part of ``patch`` that changes something (resolves at once if none). */
  function relayoutSceneIfNeeded(gd, patch) {
    if (typeof Plotly === "undefined" || !Plotly.relayout) return Promise.resolve();
    var needed = pruneSceneRelayoutPatch(gd, patch);
    if (!Object.keys(needed).length) return Promise.resolve();
    var p = Plotly.relayout(gd, needed);
    return p && typeof p.then === "function" ? p.catch(function() {}) : Promise.resolve();
  }

  function restore(gd, snap) {
    if (!snap || typeof Plotly === "undefined" || !Plotly.relayout) {
      return Promise.resolve();
    }
    trackUserInput(gd);
    if (userIsDragging(gd)) return Promise.resolve();
    var patch = pruneSceneRelayoutPatch(gd, sceneRelayoutPatchFromSnap(snap));
    if (snapIsStale(gd, snap)) delete patch["scene.camera"];
    if (!Object.keys(patch).length) return Promise.resolve();
    return Plotly.relayout(gd, patch).catch(function() {});
  }

  /** Preserve orbit only — avoids pinning stale ``scene.*axis.range`` after trace restyle / colour redraw. */
  function restoreCameraOnly(gd, snap) {
    if (!snap || typeof Plotly === "undefined" || !Plotly.relayout) {
      return Promise.resolve();
    }
    trackUserInput(gd);
    if (userIsDragging(gd) || snapIsStale(gd, snap)) return Promise.resolve();
    var patch = pruneSceneRelayoutPatch(gd, sceneRelayoutPatchCameraOnly(snap));
    if (!Object.keys(patch).length) return Promise.resolve();
    beginRestore(gd);
    var p = Plotly.relayout(gd, patch).catch(function() {});
    if (p && typeof p.then === "function") {
      return p.then(
        function() {
          endRestore(gd);
        },
        function() {
          endRestore(gd);
        }
      );
    }
    endRestore(gd);
    return Promise.resolve();
  }

  /**
   * ``restoreFn(gd, snap)`` for one step of a restore sequence that started when the user
   * had orbited ``gen0`` times: a no-op once the user has orbited again.
   */
  function restoreStepUnlessUserMoved(restoreFn, gd, snap, gen0) {
    if (orbitGeneration(gd) !== gen0) return Promise.resolve();
    return restoreFn(gd, snap);
  }

  /**
   * Re-apply orbit after late layout (aside resize, annotation relayout, ``Plotly.Plots.resize``).
   * Triple restore spans two animation frames plus a timer tick so it runs after Plotly settles.
   */
  function scheduleEnforceCamera(gd, snap, onDone) {
    var pin = cloneSnap(snap);
    if (!pin) {
      if (typeof onDone === "function") {
        try {
          onDone();
        } catch (eDone) { /* ignore */ }
      }
      return;
    }
    // The view is put back over two frames and two timers: the page owes it till then.
    var release = global.CryoPagePending
      ? global.CryoPagePending.hold("camera restore")
      : function() {};
    function finish() {
      release();
      var live = snapshot(gd);
      if (snapHasCamera(live)) {
        setPinnedSnap(gd, live);
      } else if (snapHasCamera(pin)) {
        setPinnedSnap(gd, pin);
      }
      if (typeof onDone === "function") {
        try {
          onDone();
        } catch (eDone2) { /* ignore */ }
      }
    }
    trackUserInput(gd);
    var gen0 = orbitGeneration(gd);
    function chainRestore(ms) {
      return new Promise(function(res) {
        setTimeout(function() {
          var p = restoreStepUnlessUserMoved(restorePinnedView, gd, pin, gen0);
          var c = p && typeof p.then === "function" ? p.catch(function() {}) : Promise.resolve();
          c.then(res);
        }, ms);
      });
    }
    requestAnimationFrame(function() {
      var p0 = restoreStepUnlessUserMoved(restorePinnedView, gd, pin, gen0);
      var c0 = p0 && typeof p0.then === "function" ? p0.catch(function() {}) : Promise.resolve();
      c0.then(function() {
        requestAnimationFrame(function() {
          var p1 = restoreStepUnlessUserMoved(restorePinnedView, gd, pin, gen0);
          var c1 = p1 && typeof p1.then === "function" ? p1.catch(function() {}) : Promise.resolve();
          c1.then(function() {
            chainRestore(0)
              .then(function() { return chainRestore(50); })
              .then(function() { return chainRestore(150); })
              .then(finish);
          });
        });
      });
    });
  }

  function markerRestyleUpdateFromFigure(fig) {
    var tr = fig.data[0];
    var upd = {
      marker: [tr.marker],
      customdata: [tr.customdata],
    };
    if (tr.text !== undefined) upd.text = [tr.text];
    if (tr.textfont !== undefined) upd.textfont = [tr.textfont];
    if (tr.textposition !== undefined) upd.textposition = [tr.textposition];
    if (tr.hovertemplate !== undefined) upd.hovertemplate = [tr.hovertemplate];
    if (tr.mode !== undefined) upd.mode = [tr.mode];
    return upd;
  }

  function traceCanMarkerRestyle(fig, gd) {
    if (!fig || !fig.data || !fig.data[0] || !gd || !gd.data || !gd.data[0]) {
      return false;
    }
    if (!PLOTLY || typeof PLOTLY.rowsEqualLength !== "function") {
      return false;
    }
    var tr = fig.data[0];
    var live = gd.data[0];
    return !!(tr.x && live.x && PLOTLY.rowsEqualLength(tr.x, live.x));
  }

  function traceRestyleFromFigure(fig, gd) {
    if (!traceCanMarkerRestyle(fig, gd)) {
      return Promise.resolve(false);
    }
    if (typeof Plotly === "undefined" || !Plotly.restyle) {
      return Promise.resolve(false);
    }
    var upd = markerRestyleUpdateFromFigure(fig);
    var p = Plotly.restyle(gd, upd, [0]);
    return p && typeof p.then === "function" ? p.then(function() { return true; }) : Promise.resolve(true);
  }

  /**
   * Marker/colour restyle plus camera in one ``Plotly.update`` — scatter3d resets orbit if the
   * camera is restored only in a follow-up relayout after ``Plotly.restyle``.
   */
  function traceMarkerRestylePreservingCamera(fig, gd, pin) {
    if (!traceCanMarkerRestyle(fig, gd)) {
      return Promise.resolve(false);
    }
    if (typeof Plotly === "undefined") {
      return Promise.resolve(false);
    }
    var upd = markerRestyleUpdateFromFigure(fig);
    var pinSnap = snapHasCamera(pin) ? cloneSnap(pin) : null;
    if (pinSnap && typeof Plotly.update === "function") {
      var viewPatch = snapHasAxisRanges(pinSnap)
        ? sceneRelayoutPatchFromSnap(pinSnap)
        : sceneRelayoutPatchCameraOnly(pinSnap);
      var layoutPatch = Object.assign(viewPatch, disableSceneSelectionRelayoutPatch());
      /* The pin dates from before the figure was requested. If the user has orbited
         in the meantime, redraw with the view on screen instead of jerking it back. */
      trackUserInput(gd);
      if (userIsDragging(gd) || snapIsStale(gd, pin)) {
        var liveCamera = resolveCameraFromGd(gd);
        if (liveCamera) layoutPatch["scene.camera"] = liveCamera;
      }
      beginRestore(gd);
      var pUpd = Plotly.update(gd, upd, layoutPatch, [0]);
      var chain = pUpd && typeof pUpd.then === "function" ? pUpd.catch(function() {}) : Promise.resolve();
      return chain.then(
        function() {
          endRestore(gd);
          return true;
        },
        function() {
          endRestore(gd);
          return true;
        }
      );
    }
    if (!Plotly.restyle) {
      return Promise.resolve(false);
    }
    var p = Plotly.restyle(gd, upd, [0]);
    return p && typeof p.then === "function" ? p.then(function() { return true; }) : Promise.resolve(true);
  }

  function traceCoordsRestyleFromFigure(fig) {
    if (!fig || !fig.data || !fig.data[0]) return {};
    return traceArrayUpdateFromFigure(fig);
  }

  function relayoutCameraAndAxisPatch(pin, layout, includeAxisRanges) {
    var patch = sceneRelayoutPatchCameraOnly(pin);
    if (includeAxisRanges) {
      if (snapHasAxisRanges(pin)) {
        var pinAxis = sceneRelayoutPatchFromSnap(pin);
        Object.keys(pinAxis).forEach(function(k) {
          if (k !== "scene.camera") patch[k] = pinAxis[k];
        });
      } else if (layout) {
        Object.assign(patch, sceneAxisRangeRelayoutPatchFromLayout(layout));
      }
    }
    Object.assign(patch, disableSceneSelectionRelayoutPatch());
    return patch;
  }

  /** Camera plus pinned axis limits — never server layout ranges on legend filter redraws. */
  function relayoutPreserveViewPatch(pin) {
    var patch = sceneRelayoutPatchFromSnap(pin);
    Object.assign(patch, disableSceneSelectionRelayoutPatch());
    return patch;
  }

  /**
   * Patch ``fig.layout.scene`` on an incoming figure JSON so ``Plotly.react`` applies the
   * user's orbit/zoom instead of the server defaults (colour-only redraws).
   */
  function applySnapshotToFigureLayout(fig, snap) {
    if (!fig || !fig.layout || !snap) return;
    try {
      fig.layout.scene = fig.layout.scene || {};
      var scn = fig.layout.scene;
      if (snap.camera && typeof snap.camera === "object") {
        scn.camera = JSON.parse(JSON.stringify(snap.camera));
      }
      function applyRange(axisName, rangeArr) {
        if (!rangeArr || rangeArr.length < 2) return;
        scn[axisName] = scn[axisName] || {};
        scn[axisName].range = [rangeArr[0], rangeArr[1]];
        scn[axisName].autorange = false;
      }
      applyRange("xaxis", snap.xrange);
      applyRange("yaxis", snap.yrange);
      applyRange("zaxis", snap.zrange);
    } catch (e) { /* ignore */ }
  }

  function layoutPatchWithoutScene(layout) {
    var patch = {};
    if (!layout || typeof layout !== "object") return patch;
    Object.keys(layout).forEach(function(k) {
      if (k === "scene") return;
      patch[k] = layout[k];
    });
    return patch;
  }

  /** Axis limits from server layout without replacing ``scene.camera``. */
  function sceneAxisRangeRelayoutPatchFromLayout(layout) {
    var patch = {};
    var scn = layout && layout.scene;
    if (!scn || typeof scn !== "object") return patch;
    ["xaxis", "yaxis", "zaxis"].forEach(function(ax) {
      var axis = scn[ax];
      if (!axis || !axis.range || axis.range.length < 2) return;
      patch["scene." + ax + ".range"] = [axis.range[0], axis.range[1]];
      patch["scene." + ax + ".autorange"] = false;
    });
    return patch;
  }

  function traceArrayUpdateFromFigure(fig) {
    if (!fig || !fig.data || !fig.data[0]) return {};
    var tr = fig.data[0];
    var upd = {
      x: [tr.x],
      y: [tr.y],
      z: [tr.z],
      mode: [tr.mode],
      marker: [tr.marker],
      customdata: [tr.customdata],
    };
    if (tr.text !== undefined) upd.text = [tr.text];
    if (tr.textfont !== undefined) upd.textfont = [tr.textfont];
    if (tr.textposition !== undefined) upd.textposition = [tr.textposition];
    if (tr.hovertemplate !== undefined) upd.hovertemplate = [tr.hovertemplate];
    if (tr.ids !== undefined) upd.ids = [tr.ids];
    return upd;
  }

  function disableSceneSelectionRelayoutPatch() {
    return {
      "scene.dragmode": "orbit",
      selections: [],
    };
  }

  function stripSceneAxisRangesFromFigureLayout(fig) {
    if (!fig || !fig.layout || !fig.layout.scene) return;
    var scn = fig.layout.scene;
    ["xaxis", "yaxis", "zaxis"].forEach(function(axName) {
      var ax = scn[axName];
      if (!ax || typeof ax !== "object") return;
      delete ax.range;
      delete ax.autorange;
    });
  }

  /**
   * Merge ``pin`` with live axis limits from ``gd`` when the pin only has a camera
   * (common before discrete legend toggles that replace the trace via ``Plotly.react``).
   */
  function effectiveViewSnapForRedraw(gd, pin) {
    var out = cloneSnap(pin);
    var live = null;
    try {
      live = snapshot(gd);
    } catch (e) { /* ignore */ }
    if (!live) return out;
    if (!out) return cloneSnap(live);
    if (!out.camera && live.camera) {
      out.camera = JSON.parse(JSON.stringify(live.camera));
    }
    if (!snapHasAxisRanges(out)) {
      if (live.xrange) out.xrange = live.xrange.slice();
      if (live.yrange) out.yrange = live.yrange.slice();
      if (live.zrange) out.zrange = live.zrange.slice();
    }
    return out;
  }

  /**
   * Before ``Plotly.react`` on same-axes legend filters: drop server ``scene.*.range`` and
   * apply the user's current view (orbit + zoom box).
   */
  function prepareFigureSceneForPinnedViewRedraw(fig, gd, pin) {
    if (!fig || !fig.layout || !pin || !gd) return null;
    var view = effectiveViewSnapForRedraw(gd, pin);
    if (!view || !snapHasCamera(view)) return null;
    stripSceneAxisRangesFromFigureLayout(fig);
    applySnapshotToFigureLayout(fig, view);
    return view;
  }

  function restorePinnedView(gd, snap) {
    return snapHasAxisRanges(snap) ? restore(gd, snap) : restoreCameraOnly(gd, snap);
  }

  /** Orbit only for colour-covariate / marker restyle redraws (server axis limits stay authoritative). */
  function applySnapshotCameraOnlyToFigureLayout(fig, snap) {
    if (!fig || !fig.layout || !snap || !snap.camera || typeof snap.camera !== "object") return;
    try {
      fig.layout.scene = fig.layout.scene || {};
      fig.layout.scene.camera = JSON.parse(JSON.stringify(snap.camera));
    } catch (e) { /* ignore */ }
  }

  global.CryoPlotlyScatter3dScene = {
    snapshot: snapshot,
    snapHasCamera: snapHasCamera,
    snapHasAxisRanges: snapHasAxisRanges,
    getPinnedSnap: getPinnedSnap,
    setPinnedSnap: setPinnedSnap,
    isRestoring: isRestoring,
    cameraEyeDiffers: cameraEyeDiffers,
    applySnapshotToFigureLayout: applySnapshotToFigureLayout,
    applySnapshotCameraOnlyToFigureLayout: applySnapshotCameraOnlyToFigureLayout,
    stripSceneAxisRangesFromFigureLayout: stripSceneAxisRangesFromFigureLayout,
    effectiveViewSnapForRedraw: effectiveViewSnapForRedraw,
    prepareFigureSceneForPinnedViewRedraw: prepareFigureSceneForPinnedViewRedraw,
    restorePinnedView: restorePinnedView,
    sceneRelayoutPatchFromSnap: sceneRelayoutPatchFromSnap,
    sceneRelayoutPatchCameraOnly: sceneRelayoutPatchCameraOnly,
    restore: restore,
    restoreCameraOnly: restoreCameraOnly,
    scheduleEnforceCamera: scheduleEnforceCamera,
    cloneSnap: cloneSnap,
    layoutPatchWithoutScene: layoutPatchWithoutScene,
    sceneAxisRangeRelayoutPatchFromLayout: sceneAxisRangeRelayoutPatchFromLayout,
    traceArrayUpdateFromFigure: traceArrayUpdateFromFigure,
    traceCoordsRestyleFromFigure: traceCoordsRestyleFromFigure,
    traceRestyleFromFigure: traceRestyleFromFigure,
    traceMarkerRestylePreservingCamera: traceMarkerRestylePreservingCamera,
    normalizeSceneCamera: normalizeSceneCamera,
    plotlyDefaultSceneCamera: plotlyDefaultSceneCamera,
    resolveCameraFromGd: resolveCameraFromGd,
    relayoutCameraAndAxisPatch: relayoutCameraAndAxisPatch,
    relayoutPreserveViewPatch: relayoutPreserveViewPatch,
    disableSceneSelectionRelayoutPatch: disableSceneSelectionRelayoutPatch,
    camerasMatch: camerasMatch,
    glSceneAxisRange: glSceneAxisRange,
    sceneContextLost: sceneContextLost,
    pinAutorangedSceneAxes: pinAutorangedSceneAxes,
    pruneSceneRelayoutPatch: pruneSceneRelayoutPatch,
    relayoutSceneIfNeeded: relayoutSceneIfNeeded,
    cameraOnlySnap: cameraOnlySnap,
    trackUserInput: trackUserInput,
    userIsDragging: userIsDragging,
    snapIsStale: snapIsStale,
  };
})(typeof window !== "undefined" ? window : globalThis);
