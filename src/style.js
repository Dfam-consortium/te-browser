import {FONT} from './theme.js'

export const CSS = `
.teb{position:relative;font:13px/1.4 ${FONT};color:#1f2933;background:#fff;border:1px solid #dde2e7;border-radius:6px;outline:none;color-scheme:light}
.teb *{box-sizing:border-box}
.teb:focus-visible{border-color:#2a78d6}
.teb-bar{display:flex;flex-wrap:wrap;align-items:center;gap:8px;padding:8px 12px;border-bottom:1px solid #dde2e7}
.teb-title{font-weight:600;font-size:14px}
.teb-sub{color:#5b6773}
.teb-space{flex:1}
.teb button,.teb select,.teb input{font:inherit;color:inherit;background:#fff;border:1px solid #c3cad2;border-radius:4px;height:26px;padding:0 8px}
.teb button{cursor:pointer}
.teb button:hover{background:#f1f4f7}
.teb :is(button,select,input):focus-visible{outline:2px solid #2a78d6;outline-offset:1px}
.teb button[aria-pressed=true]{background:#1f2933;border-color:#1f2933;color:#fff}
.teb-locus{width:120px}
.teb-seg{display:inline-flex}
.teb-seg button{border-radius:0;margin-left:-1px}
.teb-seg button:first-child{border-radius:4px 0 0 4px;margin-left:0}
.teb-seg button:last-child{border-radius:0 4px 4px 0}
.teb-head{position:relative;display:flex;flex-wrap:wrap;align-items:center;gap:4px 12px;padding:7px 62px 5px 12px;border-top:1px solid #e9edf0;font-size:12px}
.teb-head b{font-weight:600}
.teb-head label{display:inline-flex;align-items:center;gap:5px;color:#5b6773}
.teb-head :is(button,select){height:22px;padding:0 6px;font-size:12px}
.teb-head input[type=range]{width:80px;padding:0;height:16px}
.teb-head input[type=checkbox]{height:auto;margin:0}
.teb-more::after{content:'';display:inline-block;margin-left:6px;border:4px solid transparent;border-top-color:currentColor;border-bottom:0;vertical-align:2px}
.teb-more[aria-expanded=true]::after{border:4px solid transparent;border-bottom-color:currentColor;border-top:0}
.teb-options{flex-basis:100%;display:flex;flex-wrap:wrap;gap:4px 14px;background:#f6f7f9;border-radius:4px;padding:5px 8px}
.teb .teb-head .teb-handle{width:14px;height:18px;padding:0;margin-right:-4px;border:0;cursor:grab;touch-action:none;background:radial-gradient(circle,#8a96a3 1.1px,transparent 1.5px) center/5px 5px}
.teb .teb-head .teb-handle:hover{background-color:#e9edf0}
.teb .teb-head .teb-handle:active{cursor:grabbing}
.teb .teb-head .teb-hide{position:absolute;top:7px;right:10px;border-color:transparent;color:#5b6773;padding:0 5px;font-size:15px;line-height:1}
.teb .teb-head .teb-size{position:absolute;top:7px;right:34px;border-color:transparent;color:#5b6773;padding:0 5px;display:inline-flex;align-items:center}
.teb .teb-head :is(.teb-size,.teb-hide):hover{border-color:#c3cad2}
.teb-moving{opacity:.45}
.teb-dropline{position:absolute;left:0;right:0;height:3px;background:#2a78d6;display:none;z-index:7;pointer-events:none}
.teb-legend{display:flex;flex-wrap:wrap;gap:2px 10px;color:#5b6773}
.teb-legend i{display:inline-block;width:10px;height:10px;margin-right:4px;vertical-align:-1px}
.teb-legend i.line{height:2px;vertical-align:3px}
.teb-body{position:relative;overflow-x:hidden;scrollbar-width:thin}
.teb-body canvas{position:sticky;top:0;display:block;cursor:crosshair}
.teb-grip{height:6px;cursor:ns-resize;background:linear-gradient(#c3cad2,#c3cad2) center/28px 2px no-repeat}
.teb-grip:hover{background-color:#f1f4f7}
.teb-tracks{position:relative;user-select:none}
.teb-v,.teb-h{position:absolute;pointer-events:none;background:#1f2933;opacity:.45;display:none;z-index:3}
.teb-v{width:1px;top:0;bottom:0}
.teb-h{height:1px}
.teb-pos{position:absolute;pointer-events:none;display:none;z-index:4;background:#1f2933;color:#fff;font-size:11px;line-height:16px;padding:0 5px;border-radius:3px;white-space:nowrap;font-variant-numeric:tabular-nums}
.teb-sel{position:absolute;pointer-events:none;display:none;z-index:2;top:0;bottom:0;background:#2a78d6;opacity:.15}
.teb-tip{position:absolute;z-index:6;display:none;max-width:420px;background:#fff;border:1px solid #c3cad2;border-radius:5px;box-shadow:0 3px 12px rgba(20,30,40,.16);padding:7px 10px;font-size:12px;pointer-events:none;user-select:text}
.teb-tip.pinned{pointer-events:auto}
.teb-tip h4{margin:0 0 3px;font-size:12px;font-weight:600;overflow-wrap:anywhere}
.teb-tip table{border-collapse:collapse}
.teb-tip td{padding:0 10px 0 0;vertical-align:top;overflow-wrap:anywhere}
.teb-tip td:first-child{color:#5b6773;white-space:nowrap}
.teb-tip div{display:flex;flex-wrap:wrap;gap:5px;margin-top:6px}
.teb-tip button{height:22px;padding:0 6px;font-size:12px}
.teb-msg{padding:8px 12px;color:#a02622;background:#fdf1f0;border-bottom:1px solid #f2d3d0;display:none}
.teb-pop{position:relative;display:inline-block}
.teb-pop>div{display:none;position:absolute;right:0;top:30px;z-index:8;background:#fff;border:1px solid #c3cad2;border-radius:5px;box-shadow:0 3px 12px rgba(20,30,40,.16);padding:8px;width:220px}
.teb-pop.open>div{display:grid;gap:6px}
.teb-pop label{display:flex;align-items:center;gap:6px}
.teb-pop input{height:auto;margin:0;flex:none}
.teb-drop{outline:2px dashed #2a78d6;outline-offset:-4px}
`
