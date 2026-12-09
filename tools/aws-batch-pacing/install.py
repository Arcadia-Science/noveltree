"""Build the NovelTree AWS Batch pacing plugin for Nextflow 25.10.4 on Linux."""
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile


def fetch(url, path):
    subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location",
                    "--retry", "3", "--output", str(path), url], check=True)


def install():
    home = Path(os.environ.get("NXF_HOME", Path.home() / ".nextflow"))
    jar = home / "framework/25.10.4/nextflow-25.10.4-one.jar"
    if not jar.is_file():
        raise SystemExit("Run NXF_VER=25.10.4 nextflow -version first.")
    plugins = Path(os.environ.get("NXF_PLUGINS_DIR", home / "plugins")).resolve()
    plugins.mkdir(parents=True, exist_ok=True)
    dest = plugins / "nf-amazon-3.4.4-nt.1"
    patch = Path(__file__).with_name("nf-amazon.patch").resolve()
    digest = hashlib.sha256(patch.read_bytes()).hexdigest()
    marker = dest / ".noveltree-patch-sha256"
    if dest.exists():
        if marker.is_file() and marker.read_text().strip() == digest:
            print(dest)
            return
        raise SystemExit(f"Another build exists at {dest}. Select a separate NXF_PLUGINS_DIR.")

    with tempfile.TemporaryDirectory(dir=plugins) as tmp:
        work = Path(tmp)
        archive = work / "stock.zip"
        fetch("https://registry.nextflow.io/api/v1/plugins/nf-amazon/3.4.4/download/nf-amazon-3.4.4.zip", archive)
        if hashlib.sha256(archive.read_bytes()).hexdigest() != "677f69b82f63a43cb5809eb61d7045846a10af394d29168211c9a3c74fa39ac7":
            raise SystemExit("Unexpected nf-amazon 3.4.4 archive checksum.")
        build = work / "plugin"
        with zipfile.ZipFile(archive) as stock:
            stock.extractall(build)
        revision = "701c82c1035b5813d0cbcfe60fb83d209743934c"
        base = Path("plugins/nf-amazon/src/main/nextflow/cloud/aws")
        sources = [base / "batch/AwsBatchExecutor.groovy", base / "config/AwsBatchConfig.groovy"]
        for src in sources:
            (work / src.parent).mkdir(parents=True, exist_ok=True)
            fetch(f"https://raw.githubusercontent.com/nextflow-io/nextflow/{revision}/{src}", work / src)
        subprocess.run(["patch", "--batch", "-p1", "-i", str(patch)], cwd=work, check=True)
        classes = build / "classes"
        subprocess.run(["java", "-cp", f"{jar.resolve()}:{classes}:{build}/lib/*",
                        "org.codehaus.groovy.tools.FileSystemCompiler", "-d", str(classes),
                        *map(str, sources)], cwd=work, check=True)
        manifest = classes / "META-INF/MANIFEST.MF"
        data = manifest.read_bytes()
        version = b"Plugin-Version: 3.4.4\r\n"
        if data.count(version) != 1:
            raise SystemExit("Unexpected stock plugin manifest.")
        manifest.write_bytes(data.replace(version, b"Plugin-Version: 3.4.4-nt.1\r\n"))
        (build / marker.name).write_text(digest + "\n")
        build.rename(dest)
    print(dest)


if __name__ == "__main__":
    install()
