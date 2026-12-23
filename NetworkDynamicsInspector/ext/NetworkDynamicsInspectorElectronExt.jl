module NetworkDynamicsInspectorElectronExt

using NetworkDynamicsInspector: NetworkDynamicsInspector as NDI
using Electron: Electron, windows
using Bonito: Bonito, HTTPServer

const ELECTRON_APP = Ref{Any}(nothing)

function NDI.serve_app(::NDI.ElectronDisp, app)
    display(get_electron_display(), app)
    NDI.DISPLAY_STATE.app = app
    nothing
end

function NDI.close_display(::NDI.ElectronDisp; strict=false)
    disp = NDI.DISPLAY_STATE.electron
    # Closes our Bonito handler (and its session) and the window, but leaves the
    # shared asset server and the Electron application alone.
    isnothing(disp) || close(disp)
    NDI.DISPLAY_STATE.electron = nothing

    if haswindow()
        @info "Close existing Windows"
        while length(windows(ELECTRON_APP[]))>0
            close(first(windows(ELECTRON_APP[])))
        end
    end
    if strict
        close_application()
    end
    nothing
end

"""
    get_electron_display()

Our window paired with a `BrowserDisplay` that serves the page without opening a
browser tab. It is reused while the window is alive, so a repeated `inspect`
swaps the DOM in place instead of reloading the page.

Reuse breaks if the app carries a `Bonito.ConnectionIndicator`: Bonito then finds
the indicator's node instead of the app when swapping, and the UI renders twice.
"""
function get_electron_display()
    disp = NDI.DISPLAY_STATE.electron
    if !isnothing(disp) && disp.window.window.exists
        return disp
    end
    # the window is gone, but the old handler and its session may still be open
    isnothing(disp) || close(disp)
    disp = HTTPServer.ElectronDisplay(
        HTTPServer.EWindow(NDI.get_electron_app(), NDI.get_electron_window()),
        HTTPServer.BrowserDisplay(; open_browser=false)
    )
    NDI.DISPLAY_STATE.electron = disp
    return disp
end

function NDI.get_electron_window()
    app = NDI.get_electron_app()

    any(w -> !w.exists, windows(app)) && @warn "App contains reference to nonexistent window(s)"

    window = if isempty(windows(app))
        x, y = NDI.CURRENT_DISPLAY[] isa NDI.ElectronDisp ? NDI.CURRENT_DISPLAY[].resolution : (1200, 800)
        opts = Dict(:width => x, :height => y, :webPreferences => Dict(:enableRemoteModule => true))
        @info "Create new Electron Window with $opts"
        Electron.Window(app, opts)
    else
        length(windows(app)) != 1 && @warn "App contains multiple windows"
        first(windows(app))
    end

    return window
end
haswindow() = hasapp() && !isempty(windows(ELECTRON_APP[]))

function NDI.get_electron_app()
    if !hasapp()
        additional_electron_args = [
            "--disable-logging",
            "--no-sandbox",
            "--user-data-dir=$(mktempdir())",
            "--disable-features=AccessibilityObjectModel",
            "--enable-unsafe-swiftshader",        # ← allow SwiftShader fallback
        ]
        if haskey(ENV, "GITHUB_ACTIONS")
            # Software WebGL for headless CI. Recent Electron only accepts the
            # ANGLE spelling, a bare `--use-gl=swiftshader` leaves canvases blank.
            append!(additional_electron_args, [
                "--use-gl=angle",
                "--use-angle=swiftshader",
                "--ignore-gpu-blocklist",
            ])
        end
        ELECTRON_APP[] = Electron.Application(; additional_electron_args)
    end
    ELECTRON_APP[]
end
hasapp() = !isnothing(ELECTRON_APP[]) && ELECTRON_APP[].exists

function close_application()
    if hasapp()
        @info "Close Electron Application"
        close(ELECTRON_APP[])
    end
end

function NDI.toggle_devtools()
    if haswindow()
        Electron.toggle_devtools(NDI.get_electron_window())
    else
        error("No window to toggle devtools!")
    end
end
NDI.has_electron_window() = haswindow()


end
