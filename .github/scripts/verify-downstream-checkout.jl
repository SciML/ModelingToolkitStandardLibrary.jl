import ModelingToolkitStandardLibrary

checkout = realpath(ENV["GITHUB_WORKSPACE"])
loaded = realpath(pkgdir(ModelingToolkitStandardLibrary))
@assert loaded == checkout "Downstream loaded ModelingToolkitStandardLibrary from $loaded; expected $checkout"
println("Downstream loaded ModelingToolkitStandardLibrary from the checkout")
