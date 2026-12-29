# God's Palette app: Julia does the math and serves the window, on this computer only.
include("palette.jl")
using Sockets
const ROOT = normpath(joinpath(@__DIR__, "..")); const PORT = parse(Int, get(ENV, "PALETTE_PORT", "8770")); const STARTED = time()
const HOSTS = ("127.0.0.1:$PORT", "localhost:$PORT"); const OPEN = Ref(0); const SEEN = Ref(false); const LEFT = Ref(time()); const PROBLEM = Ref("")
const PACK = Ref{Union{Nothing,Palette.Pack}}(nothing); const PAGE = Ref{Vector{UInt8}}(UInt8[])
quote_(s) = "\"" * replace(string(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\r" => "", "<" => "\\u003c") * "\""
# the map page as it is on the site, with the drawn places swapped for the ones Julia just worked out
function mappage(p)
    h = read(joinpath(ROOT, "cards", "layers", "index.html"), String)
    h = replace(h, r"https://cdnjs\.cloudflare\.com/[^\"]*three\.min\.js" => "/three.min.js"); bad = Set(p.missed)
    at = "{" * join((quote_(id) * ":[" * join(round.(v; digits=4), ",") * "]" for (id, v) in p.placed if !(id in bad)), ",") * "}"
    mark = "/*ENDMAP*/;"; occursin(mark, h) || error("The map page has changed shape: can't find where its data ends")
    h = replace(h, mark => mark * "{const J=" * at * ";let k=0;D.L.forEach(n=>{if(J[n[0]]){n[5]=J[n[0]];k++}});window.JULIA=k}"; count=1)
    ok = Palette.passed(p); io = IOBuffer(); Palette.report(p, io); txt = replace(String(take!(io)), "&" => "&amp;", "<" => "&lt;")
    pill = """<style>#jl{position:absolute;left:16px;bottom:128px;z-index:1;font-size:14px;color:var(--dim)}#jl summary{cursor:pointer;list-style:none;border:1px solid $(ok ? "var(--teal)" : "#FF4BCB");border-radius:99px;padding:4px 12px;background:#101014e8;color:$(ok ? "var(--teal)" : "#FF4BCB")}#jl summary::-webkit-details-marker{display:none}#jl pre{position:absolute;left:0;bottom:36px;margin:0;padding:14px;background:var(--panel);border:1px solid var(--line);border-radius:12px;color:var(--ink);font:13px/1.5 Consolas,monospace;max-width:92vw;overflow:auto}@media(max-width:640px){#jl{bottom:176px}}</style>
<details id="jl"><summary>$(ok ? "Rebuilt by Julia: $(p.done) of $(p.total) match" : "Julia check: FAIL, $(p.done-length(p.missed)) of $(p.total) match")</summary><pre>$txt</pre></details><script>new EventSource('/alive')</script>"""
    h = replace(h, "</body>" => pill * "</body>"; count=1); occursin("id=\"jl\"", h) || (h *= pill)
    Vector{UInt8}(replace(h, r"<title>.*?</title>" => "<link rel=\"icon\" href=\"/icon.png\"><title>God's Palette</title>"; count=1))
end
const WAIT = Vector{UInt8}("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><title>God's Palette</title><link rel="icon" href="/icon.png"><style>body{margin:0;height:100vh;display:grid;place-content:center;justify-items:center;gap:14px;background:#101014;color:#F3F7FF;font:18px system-ui;text-align:center;padding:20px}img{width:112px}progress{width:min(340px,80vw);height:12px;accent-color:#00F6D6}p{margin:0;color:#a9b0c0;max-width:620px;white-space:pre-wrap}</style><img src="/icon.png" alt=""><b>Rebuilding the map from its angles</b><progress id="b" max="1" value="0"></progress><p id="t" role="status">Waking up Julia</p><script>new EventSource('/alive');const go=async()=>{try{const s=await(await fetch('/status')).json();if(s.problem){t.textContent='Something went wrong:\\n'+s.problem;b.remove();return}if(s.ready)return location.reload();b.value=s.total?s.done/s.total:0;t.textContent=s.total?s.done.toLocaleString('en-US')+' of '+s.total.toLocaleString('en-US'):'Reading the data'}catch(e){t.textContent='Waiting for Julia'}setTimeout(go,250)};go()</script></html>""")
status() = (p = PACK[]; "{\"ready\":$(!isempty(PAGE[])),\"done\":$(p === nothing ? 0 : p.done),\"total\":$(p === nothing ? 0 : p.total),\"pass\":$(p !== nothing && Palette.passed(p)),\"problem\":$(quote_(PROBLEM[]))}")
function reply(s, code, mime, body)
    write(s, "HTTP/1.1 $code\r\nContent-Type: $mime\r\nContent-Length: $(sizeof(body))\r\nCache-Control: no-store\r\nX-Content-Type-Options: nosniff\r\nCross-Origin-Resource-Policy: same-origin\r\nConnection: close\r\n\r\n"); write(s, body); nothing
end
# the window keeps this line open. When the last window closes, the app closes itself.
function alive(s)
    write(s, "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nCache-Control: no-store\r\nConnection: close\r\n\r\n"); OPEN[] += 1; SEEN[] = true
    try; while isopen(s); write(s, ": still here\n\n"); flush(s); sleep(2); end; catch; finally; OPEN[] -= 1; LEFT[] = time(); end
end
function answer(s)
    try
        l = split(readline(s)); host = ""; n = 0
        while true; h = readline(s); (isempty(h) || (n += 1) > 100) && break; startswith(lowercase(h), "host:") && (host = strip(h[6:end])); end
        length(l) < 2 && return
        host in HOSTS || return reply(s, "403 Forbidden", "text/plain", "Local window only")        # a website can't reach in through a borrowed name
        l[1] == "GET" || return reply(s, "405 Method Not Allowed", "text/plain", "Read only")
        path = first(split(l[2], '?'))
        if path == "/"; reply(s, "200 OK", "text/html; charset=utf-8", isempty(PAGE[]) ? WAIT : PAGE[])
        elseif path == "/status"; reply(s, "200 OK", "application/json", status())
        elseif path == "/alive"; alive(s)
        elseif path == "/three.min.js"; reply(s, "200 OK", "text/javascript", read(joinpath(@__DIR__, "vendor", "three.min.js")))
        elseif path in ("/icon.png", "/favicon.ico"); reply(s, "200 OK", "image/png", read(joinpath(@__DIR__, "icon.png")))
        elseif path == "/hello"; reply(s, "200 OK", "text/plain", "gods-palette")
        else reply(s, "404 Not Found", "text/plain", "Not found"); end
    catch e; e isa Union{Base.IOError,EOFError,ArgumentError} || println("window: ", sprint(showerror, e))
    finally; close(s); end
end
function work()
    t = time(); while !SEEN[] && time()-t < 3; sleep(.05); end      # let the window show up first, then get to work
    try
        p = Palette.load(Palette.newest(joinpath(ROOT, "cards", "release"))); PACK[] = p; yield(); Palette.rebuild!(p; step=yield); PAGE[] = mappage(p); Palette.report(p); println("ready after ", round(time()-STARTED; digits=1), " seconds")
    catch e; PROBLEM[] = sprint(showerror, e); println("PROBLEM: ", PROBLEM[]); end
    flush(stdout)
end
function main()
    door = try listen(ip"127.0.0.1", PORT) catch; println("Port $PORT is busy, so the app is probably open already."); flush(stdout); exit(3); end
    println("God's Palette is on http://127.0.0.1:$PORT with Julia $VERSION"); flush(stdout)
    @async while true; s = accept(door); @async answer(s); end
    @async work()
    while true                                              # quit 15 seconds after the last window closes, or after 3 minutes if none ever opened
        sleep(1); OPEN[] == 0 && time()-LEFT[] > (SEEN[] ? 15 : 180) && break
    end
    println("The window is closed. Goodbye."); flush(stdout); exit(0)
end
# opened from the icon there is no black window, so what Julia says goes to log.txt
if "--log" in ARGS; const LOG = open(joinpath(@__DIR__, "log.txt"), "w"); redirect_stdout(LOG); redirect_stderr(LOG); @async while true; sleep(1); flush(LOG); end; end
main()
