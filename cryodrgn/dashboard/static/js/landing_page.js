/* Dashboard landing page script. */

(function() {
  document.querySelectorAll(".landing-cards > .landing-card").forEach(function(card) {
    var slot = document.createElement("div");
    slot.className = "landing-card-slot";
    var parent = card.parentNode;
    if (!parent) return;
    parent.insertBefore(slot, card);
    slot.appendChild(card);
  });

  document.querySelectorAll(".landing-card-thumb").forEach(function(img) {
    if (img.closest(".landing-card-thumb-region")) return;
    var region = document.createElement("div");
    region.className = "landing-card-thumb-region";
    var thumbParent = img.parentNode;
    if (!thumbParent) return;
    thumbParent.insertBefore(region, img);
    region.appendChild(img);
  });

  function updateLandingTextFade(wrap, scrollEl) {
    var overflow = scrollEl.scrollHeight > scrollEl.clientHeight + 1;
    var atBottom =
      scrollEl.scrollTop + scrollEl.clientHeight >= scrollEl.scrollHeight - 2;
    wrap.classList.toggle("is-overflowing", overflow);
    wrap.classList.toggle("is-scrolled-bottom", !overflow || atBottom);
  }

  function wrapLandingCardTextScroll(box) {
    var wrap = document.createElement("div");
    wrap.className = "landing-card-text-wrap";
    var parent = box.parentNode;
    if (!parent) return null;
    parent.insertBefore(wrap, box);
    wrap.appendChild(box);
    var fade = document.createElement("div");
    fade.className = "landing-card-text-fade";
    fade.setAttribute("aria-hidden", "true");
    wrap.appendChild(fade);

    function refresh() {
      updateLandingTextFade(wrap, box);
    }
    box.addEventListener("scroll", refresh, { passive: true });
    refresh();
    return { wrap: wrap, scroll: box, refresh: refresh };
  }

  var scrollRegions = [];
  document.querySelectorAll(".landing-card-text-scroll").forEach(function(box) {
    var region = wrapLandingCardTextScroll(box);
    if (region) scrollRegions.push(region);
    var cardLink = box.closest(".landing-card-link");
    if (cardLink) {
      ["mousedown", "click", "dblclick"].forEach(function(evtName) {
        box.addEventListener(evtName, function(e) {
          e.stopPropagation();
        });
      });
    }
  });

  function refreshAllLandingTextFades() {
    for (var i = 0; i < scrollRegions.length; i++) {
      scrollRegions[i].refresh();
    }
  }

  if (scrollRegions.length) {
    var fadeTargets = scrollRegions.map(function(r) {
      return r.wrap;
    });
    fadeTargets = fadeTargets.concat(
      scrollRegions.map(function(r) {
        return r.scroll;
      })
    );
    if (window.CryoResizeObserverUtils) {
      window.CryoResizeObserverUtils.observeResize(fadeTargets, refreshAllLandingTextFades);
    } else {
      window.addEventListener("resize", refreshAllLandingTextFades);
    }
    window.addEventListener("load", refreshAllLandingTextFades);
  }
})();
