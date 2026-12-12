(function () {
  "use strict";

  function jsonReply(response) {
    return response.json().then(function (body) {
      return {ok: response.ok, j: body};
    });
  }

  function postJson(url, body) {
    return fetch(url, {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify(body)
    }).then(jsonReply);
  }

  function createLatest() {
    var pending = new Map();
    return function latest(name) {
      var token = {};
      pending.set(name, token);
      return function isCurrent() {
        return pending.get(name) === token;
      };
    };
  }

  window.CryoDashboardRequests = {
    jsonReply: jsonReply,
    postJson: postJson,
    createLatest: createLatest
  };
})();
