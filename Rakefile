%w(colorize fileutils rake/clean).each do |gem|
  begin
    require gem
  rescue LoadError
    warn "Install the #{gem} gem:\n $ (sudo) gem install #{gem}".magenta
    exit 1
  end
end
require 'shellwords'

# Maximum number of parallel compile jobs. GCC/MSVC can need a couple of GB per
# C++20 translation unit, and an over-subscribed build is a classic source of
# compiler crashes. PINS_MAX_CORE (or JOBS) caps it; 16 by default.
def pins_jobs
  require 'etc'
  cap = ENV['PINS_MAX_CORE'].to_i
  cap = 16 if cap <= 0
  n = ENV['JOBS'].to_i
  n = Etc.nprocessors if n <= 0
  [n, cap].min
end


CLEAN.clear_exclude.exclude { |fn| fn.pathmap("%f").downcase == "core" }

# Configurazione esterna (opzionale)
if File.exist?(File.expand_path('../Rakefile_configure.rb', File.dirname(__FILE__)))
  require_relative '../Rakefile_configure.rb'
elsif File.exist?(File.expand_path('../../Rakefile_configure.rb', File.dirname(__FILE__)))
  require_relative '../../Rakefile_configure.rb'
else
  COMPILE_DEBUG      = false
  COMPILE_DYNAMIC    = false
  COMPILE_EXECUTABLE = true
end

# ----------------------------------------------------------------------------
# Rilevamento OS
# ----------------------------------------------------------------------------
# MSYS2 non si riconosce dal solo RUBY_PLATFORM: a seconda del pacchetto ruby
# vale "x86_64-pc-msys", "x64-mingw-ucrt" o "x86_64-w64-mingw32", e in qualche
# installazione contiene "linux", nel qual caso il ramo /linux|cygwin/ scattava
# per primo e la build si dichiarava Linux pur usando il toolchain MinGW.
# MSYSTEM e' esportata da MSYS2 in ogni sua shell, quindi la si guarda prima;
# MSYSTEM=MSYS e' la shell POSIX e NON va trattata come MinGW.
if %w(UCRT64 MINGW64 MINGW32 CLANG64 CLANG32 CLANGARM64).include?(ENV['MSYSTEM'].to_s.upcase)
  OS = :mingw
else
  case RUBY_PLATFORM
  when /darwin/
    OS = :mac
  when /msys/
    OS = :mingw
  when /linux|cygwin/
    OS = :linux
  else
    OS = :win
  end
end

def build_type
  COMPILE_DEBUG ? 'Debug' : 'Release'
end

def install_prefix
  File.expand_path('lib', __dir__)
end

def project_root
  File.expand_path(__dir__)
end

def build_dir
  File.join(project_root, 'build')
end

def cmake_generator
  'Ninja'
end

def platform_suffix
  case OS
  when :mac
    'osx'
  when :linux
    'linux'
  when :mingw
    'mingw'
  else
    'win'
  end
end

def cleanup_install_layout
  root_lib = File.join(project_root, 'lib')
  public_lib = File.join(root_lib, 'lib')
  FileUtils.rm_rf File.join(root_lib, 'Users')

  # Root-level libraries are invalid for this project. The real Astro archive
  # and its generic symlink must live in lib/lib only.
  Dir.glob(File.join(root_lib, 'lib*.{a,dylib,so}'), File::FNM_EXTGLOB).each do |path|
    FileUtils.rm_rf(path) if File.file?(path) || File.symlink?(path)
  end

  # Dependency artifacts belong to lib3rd/lib, not to lib/lib. Keep only Astro
  # artifacts in the public library directory.
  dependency_patterns = %w[
    libGenericContainer* libLua* libquarticRootsFlocke* libUtilsLite*
  ]
  dependency_patterns.each do |pattern|
    Dir.glob(File.join(public_lib, pattern)).each do |path|
      FileUtils.rm_rf(path) if File.file?(path) || File.symlink?(path)
    end
  end
end

def cmake_configure_command(build_tests: false)
  args = [
    "-G", cmake_generator,
    "-B", build_dir,
    "-DCMAKE_BUILD_TYPE=#{build_type}",
    "-DCMAKE_INSTALL_PREFIX=#{install_prefix}",
    "-DBUILD_SHARED_LIBS=#{COMPILE_DYNAMIC ? 'ON' : 'OFF'}",
    "-DBUILD_TESTING=#{build_tests ? 'ON' : 'OFF'}",
    "-DASTRO_INSTALL=ON",
    "-DASTRO_BUILD_BENCHMARKS=OFF",
    "-DASTRO_STRICT_WARNINGS=OFF",
    "-DASTRO_ALLOW_NETWORK_FETCH=ON",
    project_root
  ]
  args.join(' ')
end

def cmake_build_command(target = nil)
  cmd = ["--build", build_dir, "--config", build_type]
  cmd += ["--target", target] if target
  cmd += ["--parallel", pins_jobs.to_s]
  cmd.join(' ')
end

# ----------------------------------------------------------------------------
# Task principali
# ----------------------------------------------------------------------------
desc "default task --> build"
task :default => :build

desc "git clean reset"
task :git_clean do
  sh "git reset --hard"
  sh "git clean -d -x -f"
end

desc "Configure CMake (without building)"
task :configure do
  puts "Configuring CMake in #{build_dir}...".green
  sh "cmake " + cmake_configure_command(build_tests: false)
end

desc "Build and install the library (does NOT compile tests)"
task :build => :configure do
  puts "Compiling and installing library...".green
  sh "cmake " + cmake_build_command('install')
  cleanup_install_layout
end

desc "Configure CMake with tests enabled"
task :configure_tests do
  puts "Configuring CMake with tests in #{build_dir}...".green
  sh "cmake " + cmake_configure_command(build_tests: true)
end

desc "Compile test executables"
task :build_tests => :configure_tests do
  puts "Compiling tests...".green
  sh "cmake " + cmake_build_command('Astro_all_tests')
  cleanup_install_layout
end

desc "Run all tests (compiles tests if needed)"
task :test => :build_tests do
  puts "Running tests...".green
  sh "ctest --test-dir #{build_dir.shellescape} --build-config #{build_type.shellescape} --output-on-failure"
end

desc "Build and run all tests (alias for test)"
task :run => :test do
  # same as test
end

desc "Clean build artifacts (keeps lib/ and lib3rd/)"
task :clean_build do
  puts "Removing build directory only...".green
  FileUtils.rm_rf build_dir
end

desc "Full clean (removes build, lib, lib3rd, bin, object files)"
task :clean do
  puts "Full cleaning...".green
  FileUtils.rm_rf build_dir
  FileUtils.rm_rf File.join(project_root, 'lib')
  FileUtils.rm_rf File.join(project_root, 'lib3rd')
  FileUtils.rm_rf File.join(project_root, 'bin')
  FileUtils.rm_f Dir.glob(File.join(project_root, '**', '*.o'))
  FileUtils.rm_f Dir.glob(File.join(project_root, '**', '*.obj'))
end

desc "Package using CPack"
task :cpack do
  puts "Creating packages...".green
  Dir.chdir(build_dir) do
    sh "cpack -C #{build_type} CPackConfig.cmake"
    sh "cpack -C #{build_type} CPackSourceConfig.cmake"
  end
end

CLOBBER.include []

# ----------------------------------------------------------------------------
# MATLAB toolbox (toolbox/CMakeLists.txt). The configure step regenerates the
# vendored sources in toolbox/src, the build puts the MEX files in toolbox/bin.
# MATLAB is found by CMake; MATLAB_ROOT (or Matlab_ROOT_DIR) overrides it,
# e.g. MATLAB_ROOT=/Applications/MATLAB_R2026b.app rake toolbox
# ----------------------------------------------------------------------------
TOOLBOX_DIR       = File.join(project_root, 'toolbox')
TOOLBOX_BUILD_DIR = File.join(TOOLBOX_DIR, 'build')

def matlab_root
  root = ENV['MATLAB_ROOT'] || ENV['Matlab_ROOT_DIR']
  return root if root && !root.empty?
  return nil unless OS == :mac
  Dir.glob('/Applications/MATLAB_R*.app').max
end

def matlab_exe
  root = matlab_root
  return File.join(root, 'bin', 'matlab') if root
  'matlab'
end

desc 'Build the MATLAB toolbox (MEX files in toolbox/bin)'
task :toolbox do
  args = ['-G', cmake_generator, '-S', TOOLBOX_DIR, '-B', TOOLBOX_BUILD_DIR,
          "-DCMAKE_BUILD_TYPE=#{build_type}"]
  args << "-DMatlab_ROOT_DIR=#{matlab_root}" if matlab_root
  puts 'Configuring the MATLAB toolbox...'.green
  sh 'cmake', *args
  puts 'Compiling the MATLAB toolbox...'.green
  sh 'cmake', '--build', TOOLBOX_BUILD_DIR, '--config', build_type, '--parallel', pins_jobs.to_s
end

desc 'Build the MATLAB toolbox and run its test suite'
task toolbox_test: :toolbox do
  cmd = "cd('#{TOOLBOX_DIR}'); astro_setup; r = run_all_tests; disp(table(r)); exit(any([r.Failed]))"
  sh matlab_exe, '-batch', cmd
end

desc 'Remove the MATLAB toolbox build directory'
task :toolbox_clean do
  FileUtils.rm_rf TOOLBOX_BUILD_DIR
end


# ----------------------------------------------------------------------------
# Documentation (doc_generate/: Doxygen -> doxysphinx -> Sphinx, see
# doc_generate/README-DOC.md). The tools come from the conda environment
# `doxygen-doc` (doc_generate/doxygen-doc-env.yml); DOC_CONDA_ENV overrides its
# name. If doxysphinx is already on PATH (environment active) it is used
# directly.
# ----------------------------------------------------------------------------
DOC_DIR       = File.join(project_root, 'doc_generate')
DOC_BUILD_DIR = File.join(DOC_DIR, 'build')
DOC_HTML_DIR  = File.join(DOC_BUILD_DIR, 'html')
DOC_SITE_DIR  = File.join(project_root, 'docs')

def tool_on_path?(name)
  ENV.fetch('PATH', '').split(File::PATH_SEPARATOR).any? do |dir|
    exe = File.join(dir, name)
    File.file?(exe) && File.executable?(exe)
  end
end

def doc_make_command
  make = ['make', 'html', "BUILD_DIR=#{DOC_BUILD_DIR}"]
  return make if tool_on_path?('doxysphinx')

  conda = ENV['CONDA_EXE']
  conda = 'conda' if conda.nil? || conda.empty?
  env   = ENV.fetch('DOC_CONDA_ENV', 'doxygen-doc')
  [conda, 'run', '--no-capture-output', '-n', env, *make]
end

def doc_warning_count(log)
  return 0 unless File.exist?(log)

  File.readlines(log).count { |l| l.include?('warning:') }
end

desc 'build the documentation (Doxygen + doxysphinx + Sphinx) in doc_generate/build/html'
task :doc do
  abort 'doxygen not found: install it (e.g. brew install doxygen) and retry'.red unless tool_on_path?('doxygen')
  Dir.chdir(DOC_DIR) do
    cmd = doc_make_command
    puts cmd.shelljoin.yellow
    sh(*cmd)
  end
  index = File.join(DOC_HTML_DIR, 'index.html')
  abort "Sphinx produced no #{index}".red unless File.exist?(index)
  %w[doxygen_warnings.log doxygen2_warnings.log].each do |name|
    n = doc_warning_count(File.join(DOC_DIR, name))
    puts "#{name}: #{n} warning(s)".send(n.zero? ? :green : :yellow)
  end
  puts "Documentation: #{index}".green
end

desc 'build the documentation and copy it into docs/ (published web pages)'
task doc_install: :doc do
  FileUtils.mkdir_p(DOC_SITE_DIR)
  # replace the old site, keeping .nojekyll (needed by GitHub Pages)
  Dir.children(DOC_SITE_DIR).each do |entry|
    next if entry == '.nojekyll'

    FileUtils.rm_rf(File.join(DOC_SITE_DIR, entry))
  end
  FileUtils.cp_r(File.join(DOC_HTML_DIR, '.'), DOC_SITE_DIR)
  FileUtils.touch(File.join(DOC_SITE_DIR, '.nojekyll'))
  puts "Documentation updated in #{DOC_SITE_DIR}".green
end

desc 'remove the generated documentation in doc_generate/ (docs/ is left alone)'
task :doc_clean do
  %w[build doxygen doxygen2].each { |d| FileUtils.rm_rf(File.join(DOC_DIR, d)) }
end
