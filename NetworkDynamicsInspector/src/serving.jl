"""
    NDIDisplay

Where the inspector app is shown: `BrowserDisp` (a tab in your default browser),
`ServerDisp` (a server at a fixed address you point a browser at yourself) or
`ElectronDisp` (a standalone window, needs `using Electron`).
"""
abstract type NDIDisplay end

@kwdef struct ElectronDisp <: NDIDisplay
    resolution::Tuple{Int, Int} = (1200, 800)
end

struct BrowserDisp <: NDIDisplay end

@kwdef struct ServerDisp <: NDIDisplay
    port::Int = 8080
    url::String = "localhost"
end

function disp_from_sym(sym::Symbol)
    if sym == :Electron
        return ElectronDisp()
    elseif sym == :Browser
        return BrowserDisp()
    elseif sym == :Server
        return ServerDisp()
    else
        error("Unknown display type: $sym")
    end
end

"""
    DisplayState

Whatever is currently showing the app. Each display kind keeps its Bonito object
in its own field, and only one of them is live at a time.

`app` is the `Bonito.App` handed over last. The server display needs it to notice
when it has to restart for a new app.
"""
@kwdef mutable struct DisplayState
    app::Any = nothing
    server::Union{Nothing,Bonito.Server} = nothing
    browser::Union{Nothing,Bonito.HTTPServer.BrowserDisplay} = nothing
    electron::Any = nothing
end
const DISPLAY_STATE = DisplayState()

"""
    serve_app(disp::NDIDisplay, app)

Show `app` on `disp`, reusing whatever is already running if it can.
"""
function serve_app(disp, app)
    if disp isa ElectronDisp
        @error "Electron.jl not available. Please install Electron.jl and `using Electron` before calling this function."
    else
        @error "Unknown display type: $disp"
    end
end

"""
    close_display(disp::NDIDisplay; strict=false)

Tear down `disp`. `strict` additionally releases process-level resources that are
otherwise kept around for reuse (currently only the Electron application).
"""
close_display(::Nothing; kwargs...) = nothing
close_display() = close_display(CURRENT_DISPLAY[]; strict=true)

####
#### Server Display
####
function serve_app(s::ServerDisp, app)
    if DISPLAY_STATE.app !== app
        close_display(s)
    end
    server = DISPLAY_STATE.server

    if isnothing(server) || !Bonito.HTTPServer.isrunning(server)
        server = Bonito.Server(app, s.url, s.port)
        @info "Inspector server started at http://$(s.url):$(s.port)"
    else
        @info "Inspector server already running at http://$(s.url):$(s.port)"
    end

    DISPLAY_STATE.server = server
    DISPLAY_STATE.app = app
    nothing
end
function close_display(::ServerDisp; kwargs...)
    server = DISPLAY_STATE.server
    if !isnothing(server) && Bonito.HTTPServer.isrunning(server)
        close_session(SESSION[])
        @info "Close running server"
        close(server)
    end
    DISPLAY_STATE.server = nothing
    nothing
end

####
#### Browser Display
####
function serve_app(::BrowserDisp, app)
    handler = DISPLAY_STATE.browser
    if isnothing(handler)
        handler = Bonito.HTTPServer.BrowserDisplay()
    end
    DISPLAY_STATE.browser = handler
    DISPLAY_STATE.app = app
    display(handler, app)
    nothing
end
function close_display(::BrowserDisp; kwargs...)
    handler = DISPLAY_STATE.browser
    # closes our handler and session, the shared asset server stays up
    isnothing(handler) || close(handler)
    DISPLAY_STATE.browser = nothing
    nothing
end


"""
    close_session(session)

Close the browser side of `session` and show the "Session closed" overlay of the
`connection_banner` right away.
"""
function close_session(session)
    if !isnothing(session) && Base.isopen(session)
        @info "Close existing session"
        # Without this the page only notices once Bonito gives up reconnecting.
        Bonito.evaljs(session, js"document.body.dataset.ndiConnection = 'closed';")
        close(session)
    end
    nothing
end

"""
    connection_banner()

Tells the user when the page lost its connection to Julia. We hook into Bonito's
connection status and mirror it onto `<body data-ndi-connection=...>`; `app.css`
decides what to show for each state.

We don't use `Bonito.ConnectionIndicator` because its DOM breaks the live DOM
swap of a cached display (the UI ends up rendered twice).
"""
function connection_banner()
    hook = js"""
    if (typeof Bonito !== 'undefined' && Bonito.register_connection_indicator) {
        let timer = null;
        const show = (status) => { document.body.dataset.ndiConnection = status; };
        Bonito.register_connection_indicator({
            onStatusChange: (status) => {
                clearTimeout(timer);
                // closed by Julia on purpose (`close_session`), only a reload helps
                if (document.body.dataset.ndiConnection === "closed") return;
                // a short reconnect should not flash the banner
                if (status === "connecting") {
                    timer = setTimeout(() => show(status), 2000);
                } else {
                    show(status);
                }
            }
        });
    }
    """
    DOM.div(
        DOM.div("Connection to Julia lost, reconnecting…"; class="ndi-reconnecting"),
        DOM.div(
            DOM.div("Session closed"; class="ndi-closed-title"),
            DOM.div("Julia is gone or the inspector was opened somewhere else.";
                class="ndi-closed-text"),
            DOM.button("Reload"; onclick="window.location.reload()");
            class="ndi-closed"
        ),
        hook;
        class="ndi-connection-banner"
    )
end

# functions defined in extension
function toggle_devtools end
function has_electron_window end
function get_electron_app end
function get_electron_window end

function save_electron_screenshot(path=joinpath(@__DIR__, "screenshot.png"), resize=true)
    sync()
    if isempty(run(get_electron_window(),
        "Array.from(document.querySelectorAll('.graphplot-col, .timeseries-col'))"))
        error("No content to screenshot!")
    end
    resize && _resize_electron_to_content()

    path = isabspath(path) ? path : joinpath(pwd(), path)
    has_electron_window()|| error("No Electron window exists!")
    winid = get_electron_window().id

    # `run(app, ...)` does not await the capture, so we watch for a flag file that
    # is written after the PNG is complete.
    donepath = path * ".done"
    rm(donepath; force=true)
    js = """
    let win = BrowserWindow.fromId($winid)
    win.webContents.capturePage().then(image => {
        require('fs').writeFileSync($(repr(path)), image.toPNG());
        require('fs').writeFileSync($(repr(donepath)), '1');
    });
    """
    sync()
    sleep(3) # make sure that axis updates and so on
    run(get_electron_app(), js)
    timed_out = Bonito.wait_for(() -> isfile(donepath); timeout=30) == :timed_out
    rm(donepath; force=true)
    timed_out && error("Screenshot was not written to $path within 30s")
    nothing
end

function _resize_electron_to_content()
    window = get_electron_window()
    js_max_h = """
    {
        let maxHeight = 0;
        Array.from(document.querySelectorAll('.graphplot-col, .timeseries-col')).forEach(el => {
            const height = el.offsetHeight;
            // console.log("Set new height", height)
            if (height > maxHeight) {
                maxHeight = height;
            }
        })
        maxHeight
    }
    """
    y = run(window, js_max_h)

    # set size
    app = get_electron_app()
    resize_js = """
    {
        let window = BrowserWindow.fromId($(window.id));
        let size = window.getSize();
        window.setSize(size[0], $y);
    }
    """
    run(app, resize_js)
    sleep(3)
end
