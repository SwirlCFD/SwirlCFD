# The documentation site, built from the docstrings of src/ and the repository's Markdown files:
#
#   julia --project=docs -e 'using Pkg; Pkg.develop(path = pwd()); Pkg.instantiate()'    # once
#   julia --project=docs docs/make.jl                                                    # into docs/build/
#
# The pages of docs/src/api/ list the docstrings. The others are written here, next to them in
# docs/src/, where git ignores them, from the READMEs, ROADMAP.md and CHANGELOG.md, so that nothing is
# said twice: each section of README.md is a page, and so is each example's README.
using Documenter, IncompressibleCFD

const ROOT = dirname(@__DIR__)
const REPO = get(ENV, "GITHUB_REPOSITORY", "Yuvraj2710/IncompressibleCFD")
const OWNER, NAME = split(REPO, '/')
const PAGES = joinpath(@__DIR__, "src")

# The pages from README.md's sections, by their headings, and those from whole files.
const SECTIONS = ["Quick start" => "quick_start.md", "Examples" => "examples.md", "Verification" => "verification.md",
                  "Performance" => "performance.md", "Architecture" => "architecture.md",
                  "Adding a discretization" => "adding_a_discretization.md", "Layout" => "layout.md", "Tests" => "tests.md"]
const CASES = filter(c -> isfile(joinpath(ROOT, "examples", c, "README.md")), readdir(joinpath(ROOT, "examples")))
const FILES = Dict("README.md" => "index.md", "ROADMAP.md" => "roadmap.md", "CHANGELOG.md" => "changelog.md",
                   ("examples/$c/README.md" => "examples/$c.md" for c in CASES)...)

anchor(heading) = replace(filter(c -> isletter(c) || isdigit(c) || c in "-_ ", lowercase(heading)), ' ' => '-')

# The target of a link in the file `from` (a path from ROOT), for the page `page`: another page, a
# figure copied next to them, or the file on GitHub. A link to a file that does not exist is an error.
function target(url, from, page)
    occursin(r"^(https?|mailto):", url) && return url
    path, fragment = match(r"^([^#]*)#?(.*)$", url).captures
    up = "../"^count('/', page)
    if isempty(path)                                    # a heading of the same file
        from == "README.md" || return url
        for (heading, p) in SECTIONS
            anchor(heading) == fragment && return up * p
        end
        error("$from links to #$fragment, which is no section of it")
    end
    file = rstrip(normpath(joinpath(dirname(from), path)), '/')
    ispath(joinpath(ROOT, file)) || error("$from links to $path, which does not exist")
    for f in (file, "$file/README.md")
        haskey(FILES, f) && return up * FILES[f] * (isempty(fragment) ? "" : "#" * fragment)
    end
    file == "examples" && return up * "examples.md"
    if endswith(file, ".png")
        mkpath(joinpath(PAGES, "assets"))
        cp(joinpath(ROOT, file), joinpath(PAGES, "assets", basename(file)); force = true)
        return up * "assets/" * basename(file)
    end
    return "https://github.com/$REPO/$(isdir(joinpath(ROOT, file)) ? "tree" : "blob")/master/$file"
end

# A file's text for its page: its links retargeted and, outside code, the underscores and asterisks
# escaped that Julia's Markdown would read as italics within a word or a formula, as in ν_t and
# u*/ln(E y*), where GitHub's does not. A table's columns without an alignment go left, as on GitHub.
function adapt(text, from, page)
    text = replace(text, r"^\[[^\]]+\]: http.*\n?"m => "")                      # the changelog's link definitions
    blocks = split(text, r"(?<=\n)(?=[ ]*```)")
    code = false
    for (k, block) in enumerate(blocks)
        fence = startswith(lstrip(block), "```")
        fence && (code = !code)
        code && continue
        # after a closing fence the block goes on with prose
        head, rest = fence ? match(r"^([^\n]*\n?)(.*)$"s, block).captures : ("", block)
        rest = replace(rest, r"\]\(([^)\s]+)\)" => s -> "](" * target(s[3:end-1], from, page) * ")")
        rest = replace(rest, r"^ *\|(?: *:?-+:? *\|)+ *$"m => row -> replace(row, r"(?<=[| ])-+(?=[| ])" => ":---"))
        parts = split(rest, r"(?=`)|(?<=`)")
        inside = false
        for (m, part) in enumerate(parts)
            part == "`" ? (inside = !inside) : inside || (parts[m] = escape_italics(part))
        end
        blocks[k] = head * join(parts)
    end
    return join(blocks)
end
# but not in links, nor the asterisks of real *italics* and **bold**
const ITALICS = r"\]\([^)]*\)|\*\*|(?<![\w*])\*[^\s*][^*]*\*(?!\w)|_|(?<=\w)\*"
escape_italics(s) = replace(s, ITALICS => m -> length(m) > 1 ? m : "\\" * m)

function write_page(page, text, from)
    file = joinpath(PAGES, page)
    mkpath(dirname(file))
    write(file, "```@meta\nEditURL = \"https://github.com/$REPO/blob/master/$from\"\n```\n\n", adapt(text, from, page))
end

let parts = split(read(joinpath(ROOT, "README.md"), String), r"^(?=## )"m)
    headings = [strip(first(split(p, '\n'))[4:end]) for p in parts[2:end]]
    headings == first.(SECTIONS) || error("README.md's sections are $headings, not those of docs/make.jl")
    write_page("index.md", first(parts), "README.md")
    for ((_, page), part) in zip(SECTIONS, parts[2:end])
        write_page(page, part[2:end], "README.md")                              # its heading now the page's, #
    end
end
for (file, page) in FILES
    file == "README.md" || write_page(page, read(joinpath(ROOT, file), String), file)
end

title(case) = String(strip(first(eachline(joinpath(ROOT, "examples", case, "README.md")))[3:end]))
makedocs(;
    sitename = "IncompressibleCFD.jl",
    authors = "Yuvraj Rathore",
    modules = [IncompressibleCFD],
    repo = Remotes.GitHub(String(OWNER), String(NAME)),
    checkdocs = :exports,                               # every docstring of an exported name is on a page
    format = Documenter.HTML(;
        canonical = "https://$(lowercase(OWNER)).github.io/$NAME/stable",
        edit_link = "master",
        size_threshold = 1_000_000,                     # the README's verification section is long
        size_threshold_warn = 500_000,
        search_size_threshold_warn = 1_000_000,
        prettyurls = get(ENV, "CI", "") == "true"),
    pages = [
        "Home" => "index.md",
        "Quick start" => "quick_start.md",
        "Examples" => ["Overview" => "examples.md"; [title(c) => "examples/$c.md" for c in CASES]],
        "API" => ["Running" => "api/running.md", "Discretizations" => "api/discretizations.md", "Problems" => "api/problems.md",
                  "Boundary conditions, solids and bodies" => "api/boundaries.md", "Scalars and buoyancy" => "api/scalars.md",
                  "Variable viscosity and density" => "api/fluids.md", "Two fluids" => "api/two_fluids.md",
                  "Turbulence" => "api/turbulence.md", "Verification" => "api/verification.md"],
        "Verification and validation" => "verification.md",
        "Development" => ["Performance" => "performance.md", "Architecture" => "architecture.md",
                          "Adding a discretization" => "adding_a_discretization.md",
                          "Layout" => "layout.md", "Tests" => "tests.md",
                          "Roadmap" => "roadmap.md", "Changelog" => "changelog.md"],
    ],
)

deploydocs(; repo = "github.com/$REPO", devbranch = "master")
