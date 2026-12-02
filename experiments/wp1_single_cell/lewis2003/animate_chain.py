"""Animate the reaction-chain trajectories and intermediate concentrations."""

import argparse
import subprocess
from dataclasses import replace
from math import isfinite
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from uuid import uuid4

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle

if not __package__:
    from project_paths import enable_direct_execution

    enable_direct_execution()

from src.single_cell.dde import ModelParameters
from src.single_cell.reaction_chain import ChainSettings, simulate_chain
from experiments.wp1_single_cell.lewis2003.project_paths import RESULTS_DIR


# Reference parameters and chain lengths from chain.py.
parameters = ModelParameters(
    a=4.5,  # mRNA translation rate (min^-1)
    b=0.23,  # protein degradation rate (min^-1)
    c=0.23,  # mRNA degradation rate (min^-1)
    k=33.0,  # maximum transcription rate (min^-1)
    n=2.0,  # Hill coefficient
    p0=40.0,  # half-maximal protein level
    tau_m=12.0,  # mean transcription delay (min)
    tau_p=2.8,  # mean translation delay (min)
)
N_m = 10
N_p = 10
chain_history = "empty"
m_init = 0
p_init = 0
t_max = 1000.0  # simulated minutes
stage_view = "both"
sample_dt = 0.2  # minutes between samples for the animation
tail_minutes = 48.0  # length of the highlighted phase trajectory
video_seconds = 50.0
fps = 20
export_dpi = 80
output_dir = RESULTS_DIR / "figures" / "animations"


def _concentration_limits(values, *, padding=0.06):
    low = min(float(np.min(values)), 0.0)
    high = float(np.max(values))
    return low, high + padding * max(high - low, 1.0)


def _stage_heatmap(axis, time, stages, *, title, cmap):
    axis.set(title=title, xlabel="Time (min)", ylabel="Stage", xlim=(time[0], time[-1]))
    cover = None
    if stages.shape[0]:
        count = stages.shape[0]
        half_step = (time[1] - time[0]) / 2
        image = axis.imshow(
            stages, origin="lower", aspect="auto", interpolation="nearest", cmap=cmap,
            extent=(time[0] - half_step, time[-1] + half_step, 0.5, count + 0.5),
            vmin=0, vmax=max(float(np.max(stages)), 1e-12),
        )
        axis.set(xlim=(time[0], time[-1]), yticks=np.linspace(1, count, min(count, 5), dtype=int))
        axis.figure.colorbar(image, ax=axis, pad=0.025, label="Concentration")
        cover = Rectangle(
            (time[0], 0), time[-1] - time[0], 1, transform=axis.get_xaxis_transform(),
            facecolor="#eef2f6", edgecolor="none", zorder=2,
        )
        axis.add_patch(cover)
    else:
        axis.set(yticks=[], ylabel="")
        axis.text(0.5, 0.5, "Direct flux (zero delay)", transform=axis.transAxes, ha="center", va="center")
    cursor = axis.axvline(time[0], color="#1c2b42", linewidth=1, zorder=3)
    return cover, cursor


def _stage_profile(axis, stages, *, title, color):
    axis.set(title=title, xlabel="Stage", ylabel="Concentration")
    count = stages.shape[0]
    if not count:
        axis.set(xticks=[], yticks=[])
        axis.text(0.5, 0.5, "Direct flux (zero delay)", transform=axis.transAxes, ha="center", va="center")
        return None

    axis.set(
        xlim=(0.5, count + 0.5), ylim=_concentration_limits(stages),
        xticks=np.linspace(1, count, min(count, 6), dtype=int),
    )
    axis.set_axisbelow(True)
    axis.grid(alpha=0.2)
    line, = axis.plot(
        np.arange(1, count + 1), stages[:, 0], color=color,
        linewidth=2.2, marker="o" if count == 1 else None,
    )
    return line


def _animation_scene(time, mrna, protein, x, y, *, a, fps, seconds, tail_minutes, stage_view, delays=None):
    """Build the figure and the frame updates shared by playback and export."""
    if time.size < 2:
        raise ValueError("the animation needs at least two samples")
    if not isfinite(fps) or fps <= 0 or not isfinite(seconds) or seconds <= 0:
        raise ValueError("fps and video duration must be finite and positive")
    if not isfinite(tail_minutes) or tail_minutes < 0:
        raise ValueError("phase tail length must be finite and nonnegative")
    if stage_view not in ("both", "profile", "heatmap"):
        raise ValueError("stage_view must be 'both', 'profile', or 'heatmap'")

    combined = stage_view == "both"
    fig, axes = plt.subplots(
        3 if combined else 2, 2, figsize=(11.8, 10.6 if combined else 7.2), layout="constrained",
    )
    time_axis, phase_axis = axes[0]
    title = rf"Reaction chain   $a={a:g}$   |   $N_m={x.shape[0]},\ N_p={y.shape[0]}$"
    if delays is not None:
        tau_m, tau_p = delays
        title += rf"   |   $\tau_m={tau_m:g},\ \tau_p={tau_p:g}$ min"
    fig.suptitle(title, fontsize=16)
    protein_color, mrna_color, phase_color = "#2166ac", "#a65f00", "#b12442"
    time_axis.set(
        title="Protein and mRNA", xlabel="Time (min)", ylabel="Concentration",
        xlim=(time[0], time[-1]),
        ylim=_concentration_limits(np.concatenate((mrna, protein)), padding=0.17),
    )
    protein_line, = time_axis.plot([], [], color=protein_color, label="Protein")
    mrna_line, = time_axis.plot([], [], color=mrna_color, label="mRNA")
    protein_dot, = time_axis.plot([], [], "o", color=protein_color, markersize=4.5)
    mrna_dot, = time_axis.plot([], [], "o", color=mrna_color, markersize=4.5)
    time_cursor = time_axis.axvline(time[0], color="#64748b", linewidth=0.8)
    timestamp = time_axis.text(
        0.025, 0.98, "", transform=time_axis.transAxes, va="top",
        bbox={"facecolor": "white", "edgecolor": "#dbe3eb", "boxstyle": "round,pad=0.3"},
    )
    time_axis.legend(loc="upper right")

    phase_axis.set(
        title="Phase trajectory", xlabel="Protein p", ylabel="mRNA m",
        xlim=_concentration_limits(protein), ylim=_concentration_limits(mrna),
    )
    phase_history, = phase_axis.plot([], [], color="#b6c1cd", linewidth=1)
    phase_tail = LineCollection([], linewidths=2.0, zorder=3)
    phase_axis.add_collection(phase_tail)
    phase_point, = phase_axis.plot([], [], "o", color=phase_color, markersize=6, zorder=4)
    phase_points = np.column_stack((protein, mrna))
    phase_segments = np.stack((phase_points[:-1], phase_points[1:]), axis=1)
    phase_rgba = to_rgba(phase_color)

    profile_axes = axes[1:, 0] if combined else axes[1]
    heatmap_axes = axes[1:, 1] if combined else axes[1]
    profiles = ()
    heatmaps = ()
    if stage_view != "heatmap":
        profiles = (
            (_stage_profile(profile_axes[0], x, title="Transcription chain profile", color="#137c69"), x),
            (_stage_profile(profile_axes[1], y, title="Translation chain profile", color="#7952a3"), y),
        )
    if stage_view != "profile":
        heatmaps = (
            _stage_heatmap(heatmap_axes[0], time, x, title="Transcription chain heatmap", cmap="viridis"),
            _stage_heatmap(heatmap_axes[1], time, y, title="Translation chain heatmap", cmap="plasma"),
        )
    for axis in (time_axis, phase_axis):
        axis.set_axisbelow(True)
        axis.grid(alpha=0.2)

    artists = (
        protein_line, mrna_line, protein_dot, mrna_dot, time_cursor, timestamp,
        phase_history, phase_tail, phase_point,
        *(line for line, _ in profiles if line is not None),
        *(artist for panel in heatmaps for artist in panel if artist is not None),
    )

    def update(index):
        now = time[index]
        shown = slice(0, index + 1)
        protein_line.set_data(time[shown], protein[shown])
        mrna_line.set_data(time[shown], mrna[shown])
        protein_dot.set_data([now], [protein[index]])
        mrna_dot.set_data([now], [mrna[index]])
        time_cursor.set_xdata([now, now])
        timestamp.set_text(f"t = {now:.1f} min")

        phase_history.set_data(protein[shown], mrna[shown])
        phase_point.set_data([protein[index]], [mrna[index]])
        start = time.searchsorted(now - tail_minutes)
        phase_tail.set_segments(phase_segments[start:index])
        colors = np.tile(phase_rgba, (index - start, 1))
        colors[:, 3] = np.linspace(0.14, 0.95, index - start)
        phase_tail.set_color(colors)

        for line, stages in profiles:
            if line is not None:
                line.set_ydata(stages[:, index])
        for cover, cursor in heatmaps:
            if cover is not None:
                cover.set_x(now)
                cover.set_width(time[-1] - now)
            cursor.set_xdata([now, now])
        return artists

    count = min(time.size, max(2, round(fps * seconds)))
    frames = np.linspace(0, time.size - 1, count, dtype=int)
    return fig, update, frames


def _play(fig, update, frames, fps):
    return FuncAnimation(
        fig, update, frames=frames, init_func=lambda: update(frames[0]),
        interval=1000 / fps, blit=True, cache_frame_data=False,
    )


def make_animation(time, mrna, protein, x, y, *, a, fps, seconds, tail_minutes, stage_view="both"):
    """Return an interactive animation using the same frames as the saved videos."""
    scene = _animation_scene(
        time, mrna, protein, x, y, a=a, fps=fps, seconds=seconds,
        tail_minutes=tail_minutes, stage_view=stage_view,
    )
    return _play(*scene, fps)


def _encode_mp4(fig, update, frames, *, ffmpeg, path, fps, dpi):
    original_canvas = fig.canvas
    original_dpi = fig.dpi
    canvas = FigureCanvasAgg(fig)
    fig.set_dpi(dpi)
    artists = sorted(update(frames[0]), key=lambda artist: artist.get_zorder())
    try:
        for artist in artists:
            artist.set_animated(True)
        canvas.draw()
        background = canvas.copy_from_bbox(fig.bbox)
        width, height = canvas.get_width_height()
        command = [
            ffmpeg, "-hide_banner", "-loglevel", "error", "-y",
            "-f", "rawvideo", "-pixel_format", "rgba", "-video_size", f"{width}x{height}",
            "-framerate", str(fps), "-i", "pipe:0", "-an",
            "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
            "-c:v", "libx264", "-preset", "fast", "-crf", "18", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", str(path),
        ]
        with subprocess.Popen(command, stdin=subprocess.PIPE) as encoder:
            try:
                for frame in frames:
                    canvas.restore_region(background)
                    update(frame)
                    for artist in artists:
                        artist.axes.draw_artist(artist)
                    encoder.stdin.write(canvas.buffer_rgba())
            finally:
                encoder.stdin.close()
            if encoder.wait():
                raise RuntimeError("FFmpeg failed to encode the MP4")
    finally:
        for artist in artists:
            artist.set_animated(False)
        fig.set_canvas(original_canvas)
        fig.set_dpi(original_dpi)


def _publish_video(source, destination):
    """Publish a complete file with the destination directory's permissions."""
    staging = destination.with_name(f".{destination.name}.{uuid4().hex}.tmp")
    try:
        with source.open("rb") as reader, staging.open("xb") as writer:
            copyfileobj(reader, writer)
        staging.replace(destination)
    finally:
        staging.unlink(missing_ok=True)


def _save_videos(fig, update, frames, *, stem, fps, dpi):
    try:
        from imageio_ffmpeg import get_ffmpeg_exe
    except ImportError as error:
        raise RuntimeError("install imageio-ffmpeg from requirements.txt to save the videos") from error

    ffmpeg = get_ffmpeg_exe()
    stem.parent.mkdir(parents=True, exist_ok=True)
    mp4 = stem.parent / f"{stem.name}.mp4"
    gif = stem.parent / f"{stem.name}.gif"
    print(f"Encoding {len(frames)} frames to MP4 and GIF", flush=True)
    with TemporaryDirectory(prefix=".chain_export_", dir=stem.parent) as temporary:
        directory = Path(temporary)
        video = directory / "animation.mp4"
        palette = directory / "palette.png"
        animated_gif = directory / "animation.gif"
        _encode_mp4(fig, update, frames, ffmpeg=ffmpeg, path=video, fps=fps, dpi=dpi)
        command = [ffmpeg, "-hide_banner", "-loglevel", "error", "-y"]
        subprocess.run(
            [*command, "-i", str(video), "-vf", "palettegen=stats_mode=diff",
             "-frames:v", "1", "-update", "1", str(palette)],
            check=True,
        )
        subprocess.run(
            [*command, "-i", str(video), "-i", str(palette),
             "-lavfi", "paletteuse=dither=bayer:bayer_scale=3:diff_mode=rectangle",
             "-loop", "0", str(animated_gif)],
            check=True,
        )
        _publish_video(video, mp4)
        _publish_video(animated_gif, gif)
    print(f"Wrote {mp4}")
    print(f"Wrote {gif}")


def _output_stem(args, param):
    if args.output is not None:
        if args.output.suffix.lower() in (".mp4", ".gif"):
            return args.output.with_suffix("")
        return args.output
    name = (
        f"chain_{args.stage_view}_a{param.a:g}_n{param.n:g}_Nm{args.n_m}_Np{args.n_p}"
        f"_tm{param.tau_m:g}_tp{param.tau_p:g}_b{param.b:g}_c{param.c:g}"
        f"_{chain_history}_t{args.start:g}-{args.t_max:g}min"
    )
    return output_dir / name


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--a", type=float, default=parameters.a, help="translation rate")
    parser.add_argument("--hill-n", type=float, default=parameters.n, help="Hill coefficient")
    parser.add_argument("--tau-m", type=float, default=parameters.tau_m, help="mean transcription delay (min)")
    parser.add_argument("--tau-p", type=float, default=parameters.tau_p, help="mean translation delay (min)")
    parser.add_argument("--b", type=float, default=parameters.b, help="protein degradation rate")
    parser.add_argument("--c", type=float, default=parameters.c, help="mRNA degradation rate")
    parser.add_argument("--n-m", type=int, default=N_m, help="number of transcription stages")
    parser.add_argument("--n-p", type=int, default=N_p, help="number of translation stages")
    parser.add_argument("--t-max", type=float, default=t_max, help="simulation end time in minutes")
    parser.add_argument("--start", type=float, default=0, help="start of the displayed time window in minutes")
    parser.add_argument(
        "--stage-view", choices=("both", "profile", "heatmap"), default=stage_view, help="view of the intermediates",
    )
    parser.add_argument("--dt", type=float, default=sample_dt, help="output sampling interval in minutes")
    parser.add_argument("--seconds", type=float, default=video_seconds, help="playback duration in seconds")
    parser.add_argument("--fps", type=int, default=fps, help="frames per second")
    parser.add_argument("--output", type=Path, help="base output path for the MP4 and GIF files")
    parser.add_argument("--show", action="store_true", help="open the animation after saving")
    args = parser.parse_args(argv)

    try:
        if not isfinite(args.start) or not 0 <= args.start < args.t_max:
            raise ValueError("--start must be between zero and --t-max")
        if not args.show:
            plt.switch_backend("Agg")
        param = replace(parameters, a=args.a, n=args.hill_n, tau_m=args.tau_m, tau_p=args.tau_p, b=args.b, c=args.c)
        time, mrna, protein, x, y = simulate_chain(
            args.t_max, args.dt, m_init=m_init, p_init=p_init,
            parameters=param,
            settings=ChainSettings(n_m=args.n_m, n_p=args.n_p, history=chain_history),
            return_intermediates=True, include_endpoint=True,
        )
        window = slice(time.searchsorted(args.start), None)
        scene = _animation_scene(
            time[window], mrna[window], protein[window], x[:, window], y[:, window],
            a=args.a, fps=args.fps, seconds=args.seconds, tail_minutes=tail_minutes,
            stage_view=args.stage_view, delays=(param.tau_m, param.tau_p),
        )
        _save_videos(*scene, stem=_output_stem(args, param), fps=args.fps, dpi=export_dpi)
        if args.show:
            animation = _play(*scene, args.fps)
            plt.show()
        plt.close(scene[0])
    except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
