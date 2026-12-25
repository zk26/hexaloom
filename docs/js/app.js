/* HexaLoom 官网交互：实时生成、主题切换、PNG 导出 */
(function () {
  'use strict';

  var H = window.Hexaloom;
  var input = document.getElementById('input');
  var preview = document.getElementById('preview');
  var heroCanvas = document.getElementById('hero-canvas');
  var byteCount = document.getElementById('byte-count');
  var inputError = document.getElementById('input-error');
  var downloadBtn = document.getElementById('download');
  var metaMask = document.getElementById('meta-mask');
  var metaPenalty = document.getElementById('meta-penalty');

  var state = {
    text: 'HexaLoom · 六织码',
    theme: 'mono',
    size: 880
  };

  // 最大文本字节数 = 有效载荷 32 − 2 字节长度头
  var MAX_BYTES = H.K - 2;

  function renderInto(canvas, text, theme, pixelSize) {
    var enc = H.encode(text);
    H.render(canvas, enc.bits, enc.mask, { theme: theme, pixelSize: pixelSize });
    return enc;
  }

  function update() {
    var raw = H.utf8Bytes(state.text);
    byteCount.textContent = raw.length + ' / ' + MAX_BYTES + ' 字节';

    if (raw.length > MAX_BYTES) {
      byteCount.classList.add('is-over');
      inputError.textContent = '超出容量 ' + (raw.length - MAX_BYTES) + ' 字节';
      downloadBtn.disabled = true;
      return;
    }
    byteCount.classList.remove('is-over');
    inputError.textContent = '';
    downloadBtn.disabled = false;

    try {
      var enc = renderInto(preview, state.text, state.theme, 880);
      metaMask.textContent = '#' + enc.mask;
      metaPenalty.textContent = enc.penalty;
    } catch (e) {
      inputError.textContent = e.message || String(e);
      downloadBtn.disabled = true;
    }
  }

  function bindChipGroup(rowId, dataKey, onPick) {
    var row = document.getElementById(rowId);
    row.addEventListener('click', function (ev) {
      var btn = ev.target.closest('button');
      if (!btn || !row.contains(btn)) return;
      row.querySelectorAll('button').forEach(function (b) {
        b.classList.remove('is-active');
        b.setAttribute('aria-checked', 'false');
      });
      btn.classList.add('is-active');
      btn.setAttribute('aria-checked', 'true');
      state[dataKey] = onPick(btn);
      update();
    });
  }

  input.addEventListener('input', function () {
    state.text = input.value;
    update();
  });

  bindChipGroup('theme-row', 'theme', function (btn) { return btn.dataset.theme; });
  bindChipGroup('size-row', 'size', function (btn) { return parseInt(btn.dataset.size, 10); });

  downloadBtn.addEventListener('click', function () {
    try {
      var enc = renderInto(preview, state.text, state.theme, state.size);
      var a = document.createElement('a');
      a.download = 'hexaloom-' + state.theme + '-' + state.size + '.png';
      a.href = preview.toDataURL('image/png');
      a.click();
      // 导出后恢复预览尺寸
      renderInto(preview, state.text, state.theme, 880);
      metaMask.textContent = '#' + enc.mask;
      metaPenalty.textContent = enc.penalty;
    } catch (e) {
      inputError.textContent = e.message || String(e);
    }
  });

  // hero 静态示例图
  try {
    var hero = renderInto(heroCanvas, 'HexaLoom · 六织码', 'jade', 440);
    document.getElementById('hero-mask').textContent = hero.mask;
    document.getElementById('stat-cells').textContent = H.CELLS.length;
    document.getElementById('stat-payload').textContent = MAX_BYTES;
  } catch (e) { /* hero 为装饰，失败不阻断 */ }

  input.value = state.text;
  update();
})();
