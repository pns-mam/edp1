# Test build of the course site with Documenter.jl (preview only: the live site is still built by tools/build.py).
#
# The Markdown files of the repository are the only sources. They are copied (never moved) to
# documenter/src, which is generated and git-ignored, and adapted on the way:
#   - README.md becomes index.md;
#   - display math  $$ ... $$  becomes a ```math block (the form Documenter documents);
#   - tools/exclude.txt is honoured, as in tools/build.py.
# Usage: julia --project=documenter documenter/make.jl
using Documenter

const ROOT = dirname(@__DIR__)
const SRC  = joinpath(@__DIR__, "src")
const SKIP = Set([".git", ".github", "docs", "tools", "documenter"])

excluded() = let f = joinpath(ROOT, "tools", "exclude.txt")
    isfile(f) ? Set(normpath(strip(l)) for l in eachline(f) if !isempty(strip(l)) && !startswith(l, "#")) : Set{String}()
end

const DISPLAY = r"^([ \t]*)\$\$(.*?)\$\$"ms

function adapt(text)
    replace(text, DISPLAY => function (m)
        mm = match(DISPLAY, m)
        ind = mm.captures[1]
        string(ind, "```math\n", strip(mm.captures[2]), "\n", ind, "```")
    end)
end

function stage()
    rm(SRC; recursive=true, force=true)
    mkpath(SRC)
    skip = excluded()
    mds = String[]
    for (dir, dirs, files) in walkdir(ROOT)
        rel = relpath(dir, ROOT)
        top = first(splitpath(rel))
        (top in SKIP || (top != "." && startswith(top, "."))) && (empty!(dirs); continue)
        for f in files
            r = normpath(joinpath(rel, f))
            r in skip && continue
            ext = lowercase(splitext(f)[2])
            if ext == ".md"
                out = r == "README.md" ? "index.md" : r
                mkpath(dirname(joinpath(SRC, out)))
                write(joinpath(SRC, out), adapt(read(joinpath(ROOT, r), String)))
                push!(mds, out)
            elseif ext in (".pdf", ".png", ".gif", ".jpg", ".jpeg", ".svg", ".csv")
                mkpath(dirname(joinpath(SRC, r)))
                cp(joinpath(ROOT, r), joinpath(SRC, r))
            end
        end
    end
    sort!(mds)
end

# Title of a page: first level-1 heading (markup removed), else the file name
function title(md)
    for l in eachline(joinpath(SRC, md))
        startswith(l, "# ") && return replace(strip(l[3:end]), r"[*_`]" => "")
    end
    return splitext(basename(md))[1]
end

# Navigation: Accueil, then one section per folder, main page (<dir>/<dir>.md) first
function navigation(mds)
    pages = Any["Accueil" => "index.md"]
    dirs = sort(unique(dirname.(filter(!=("index.md"), mds))))
    label(d) = startswith(d, "cm") ? "Cours" : startswith(d, "td") ? uppercase(d) :
               startswith(d, "tp") ? uppercase(d) : startswith(d, "exam") ? d : d
    for d in dirs
        in_d = sort(filter(m -> dirname(m) == d, mds); by = m -> (splitext(basename(m))[1] != basename(d), m))
        push!(pages, label(d) => [title(m) => m for m in in_d])
    end
    pages
end

mds = stage()

makedocs(;
    sitename = "MAM4 – EDP1",
    source   = SRC,
    build    = joinpath(@__DIR__, "build"),
    pages    = navigation(mds),
    format   = Documenter.HTML(;
        prettyurls = false,                    # pages open from a downloaded copy (file://)
        mathengine = Documenter.MathJax3(),    # same engine as the current pandoc site
        edit_link  = nothing,                  # sources are generated copies
        size_threshold = nothing,
        size_threshold_warn = nothing,
    ),
    remotes   = nothing,
    doctest   = false,
    checkdocs = :none,
    warnonly  = true,                          # preview: report problems, do not fail
)
