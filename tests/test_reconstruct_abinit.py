"""Running ab-initio volume reconstruction followed by downstream analyses."""

import pytest
import argparse
import os.path
import pickle
import shutil
import numpy as np
import nbformat
import torch
from nbconvert.preprocessors import ExecutePreprocessor
from cryodrgn import utils
from cryodrgn.commands import (
    analyze,
    abinit,
    analyze_landscape,
    analyze_landscape_full,
    eval_vol,
    filter,
    graph_traversal,
)


@pytest.mark.parametrize(
    "particles, indices, ctf",
    [
        ("hand", None, "CTF-Test.100"),
        ("toy.txt", "random-100", "CTF-Test"),
    ],
    indirect=True,
)
class TestAbinitHomo:

    model_args = [
        "--zdim",
        "0",
        "--lr",
        ".001",
        "--dim",
        "16",
        "--layers",
        "2",
        "--pe-dim",
        "4",
        "--t-extent",
        "4.0",
        "--t-ngrid",
        "2",
        "--nkeptposes",
        "4",
    ]
    # a quarter turn about the z-axis, to make poses other than those found
    quarter_turn = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])

    def get_outdir(self, tmpdir_factory, particles, ctf, indices):
        dirname = os.path.join("AbinitHomo", particles.label, ctf.label, indices.label)
        odir = os.path.join(tmpdir_factory.getbasetemp(), dirname)
        os.makedirs(odir, exist_ok=True)

        return odir

    def run_abinit(self, particles, ctf, indices, outdir, *args) -> str:
        """Train with a summary after every epoch and give the text of the log."""

        args = [particles.path, "-o", outdir, *self.model_args, *args]
        args += ["--n-imgs-pretrain", "10", "--checkpoint", "1", "--no-analysis"]
        args += ["--num-workers", "0"]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        abinit.main(parser.parse_args(args))
        with open(os.path.join(outdir, "run.log")) as f:
            return f.read()

    def test_train_model(self, tmpdir_factory, particles, ctf, indices):
        """Train the initial homogeneous model."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        args = [
            particles.path,
            "-o",
            outdir,
            *self.model_args,
            "--num-epochs",
            "3",
            "--epochs-pose-search",
            "1",
            "--n-imgs-pretrain",
            "10",
            "--no-analysis",
            "--checkpoint",
            "1",
        ]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        abinit.main(parser.parse_args(args))

        assert os.path.exists(os.path.join(outdir, "weights.2.pkl"))
        assert os.path.exists(os.path.join(outdir, "weights.3.pkl"))
        assert not os.path.exists(os.path.join(outdir, "analyze.2"))
        assert not os.path.exists(os.path.join(outdir, "analyze.3"))

    def test_load_checkpoint(self, tmpdir_factory, particles, ctf, indices):
        """Load a checkpoint and continue training."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        new_outdir = os.path.join(outdir, "checkpoint")
        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        args = [
            particles.path,
            "-o",
            new_outdir,
            "--load",
            os.path.join(outdir, "weights.3.pkl"),
            *self.model_args,
            "--num-epochs",
            "5",
            "--checkpoint",
            "3",
        ]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        abinit.main(parser.parse_args(args))
        assert not os.path.exists(os.path.join(new_outdir, "weights.4.pkl"))
        assert os.path.exists(os.path.join(new_outdir, "weights.5.pkl"))
        assert not os.path.exists(os.path.join(new_outdir, "analyze.4"))
        assert os.path.exists(os.path.join(new_outdir, "analyze.5"))

    def test_load_pose_search_checkpoint(self, tmpdir_factory, particles, ctf, indices):
        """Continue from the checkpoint of the last epoch of pose search.

        Its pose table is not filled yet: the poses that pose search found are in
        the pose file saved with it.
        """

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        stopped = os.path.join(outdir, "stopped-after-pose-search")
        os.makedirs(stopped)
        shutil.copy(os.path.join(outdir, "weights.1.pkl"), stopped)
        shutil.copy(os.path.join(outdir, "pose.1.pkl"), stopped)
        epochs = ["--num-epochs", "2", "--epochs-pose-search", "1"]
        log = self.run_abinit(
            particles, ctf, indices, stopped, "--load", "latest", *epochs
        )

        # the poses of its first SGD epoch are those of the first run
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.2.pkl"))
        new_rots, new_trans = utils.load_pkl(os.path.join(stopped, "pose.2.pkl"))
        assert np.abs(rots - np.eye(3)).max() > 0.5  # not those of a new table
        np.testing.assert_allclose(new_rots, rots, atol=0.05)
        np.testing.assert_allclose(new_trans, trans, atol=1e-3)
        pose_file = os.path.join(stopped, "pose.1.pkl")
        assert f"Initializing pose table from {pose_file}" in log
        assert "Taking the shifts in" not in log

        # without that pose file it cannot go on
        alone = os.path.join(outdir, "stopped-without-poses")
        os.makedirs(alone)
        shutil.copy(os.path.join(outdir, "weights.1.pkl"), alone)
        with pytest.raises(ValueError, match="with --load-poses"):
            self.run_abinit(particles, ctf, indices, alone, "--load", "latest", *epochs)

    def test_load_checkpoint_with_poses_and_rates(
        self, tmpdir_factory, particles, ctf, indices
    ):
        """Continue from an SGD checkpoint with other poses and learning rates."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        checkpoint = os.path.join(outdir, "weights.2.pkl")
        epochs = ["--num-epochs", "3", "--epochs-pose-search", "1"]
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.2.pkl"))
        given_rots, given_trans = rots @ self.quarter_turn, trans + 0.01
        given = os.path.join(outdir, "given.2.pkl")
        utils.save_pkl((given_rots, given_trans), given)

        # poses given with --load-poses replace those of the trained pose table
        new_outdir = os.path.join(outdir, "checkpoint-given-poses")
        args = ["--load", checkpoint, "--load-poses", given, *epochs, "--lr", "0.002"]
        args += ["--lr-rot-table", "0.0005", "--lr-trans-table", "0.02"]
        log = self.run_abinit(particles, ctf, indices, new_outdir, *args)
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.3.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=0.05)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-3)
        assert f"pose table of {checkpoint} with those in {given}." in log

        # and the learning rates given replace those saved with the optimizers
        saved = torch.load(checkpoint, weights_only=False)["optimizers_state_dict"]
        new_weights = os.path.join(new_outdir, "weights.3.pkl")
        new = torch.load(new_weights, weights_only=False)["optimizers_state_dict"]
        assert new["hypervolume"]["param_groups"][0]["lr"] == 0.002
        assert [g["lr"] for g in new["pose_table"]["param_groups"]] == [0.0005, 0.02]
        for option in ["--lr 0.002", "--lr-rot-table 0.0005", "--lr-trans-table 0.02"]:
            assert f"Training with {option}, not with the 0.001 saved in" in log
        # as in the first SGD epoch of the first run, the optimizer of the pose
        # table starts anew with these poses
        steps = new["pose_table"]["state"][0]["step"]
        assert steps == saved["pose_table"]["state"][0]["step"]

        # without --load-poses the trained pose table goes on training
        new_outdir = os.path.join(outdir, "checkpoint-new-rates")
        args = ["--load", checkpoint, *epochs, "--lr-pose-table", "0.0005"]
        log = self.run_abinit(particles, ctf, indices, new_outdir, *args)
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.3.pkl"))
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.3.pkl"))
        np.testing.assert_allclose(new_rots, rots, atol=0.05)
        np.testing.assert_allclose(new_trans, trans, atol=1e-3)
        assert "Loading poses from" not in log
        # --lr-pose-table sets the rates of both rotations and shifts
        new_weights = os.path.join(new_outdir, "weights.3.pkl")
        new = torch.load(new_weights, weights_only=False)["optimizers_state_dict"]
        assert [g["lr"] for g in new["pose_table"]["param_groups"]] == [0.0005] * 2
        assert log.count("Training with --lr-pose-table 0.0005, not with the ") == 1

    def test_load_poses(self, tmpdir_factory, particles, ctf, indices):
        """Start training from given poses, which pose search replaces."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.1.pkl"))
        given_rots, given_trans = rots @ self.quarter_turn, trans + 0.01
        given = os.path.join(outdir, "given.1.pkl")
        utils.save_pkl((given_rots, given_trans), given)

        # without pose search, SGD starts from them, as pretraining leaves them be
        new_outdir = os.path.join(outdir, "given-poses")
        epochs = ["--num-epochs", "1", "--epochs-pose-search", "0"]
        log = self.run_abinit(
            particles, ctf, indices, new_outdir, "--load-poses", given, *epochs
        )
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.0.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=1e-6)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-6)
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.1.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=0.05)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-3)
        # pose files of cryoDRGN 4.3.1 and earlier hold shifts in pixels
        assert f"Taking the shifts in {given} as fractions of the box" in log

        # poses that cannot be those of these images are refused
        too_few = os.path.join(outdir, "too-few-poses.pkl")
        utils.save_pkl((given_rots[:-1], given_trans[:-1]), too_few)
        in_pixels = os.path.join(outdir, "poses-in-pixels.pkl")
        utils.save_pkl((given_rots, np.full_like(given_trans, 2.0)), in_pixels)
        refused = os.path.join(outdir, "refused-poses")
        for poses, message in [
            (too_few, "has rotations of shape"),
            (in_pixels, "has shifts of up to 2,"),
        ]:
            with pytest.raises(ValueError, match=message):
                self.run_abinit(
                    particles, ctf, indices, refused, "--load-poses", poses, *epochs
                )

        # pose search replaces them, and SGD starts from the poses that it finds
        new_outdir = os.path.join(outdir, "given-poses-searched")
        epochs = ["--num-epochs", "2", "--epochs-pose-search", "1"]
        log = self.run_abinit(
            particles, ctf, indices, new_outdir, "--load-poses", given, *epochs
        )
        rots, _ = utils.load_pkl(os.path.join(new_outdir, "pose.1.pkl"))
        new_rots, _ = utils.load_pkl(os.path.join(new_outdir, "pose.2.pkl"))
        np.testing.assert_allclose(new_rots, rots, atol=0.05)
        assert f"Pose search in epochs 1 to 1 replaces the poses in {given}." in log
        assert "Taking the shifts in" not in log


@pytest.mark.parametrize(
    "particles, indices, ctf",
    [
        ("hand", None, "CTF-Test.100"),
        ("toy.txt", "random-100", "CTF-Test"),
        ("toy.star", "first-100", "CTF-Test"),
    ],
    indirect=True,
    ids=["hand,no.ind", "toy.txt,ind.rand.100", "toy.star,ind.f100"],
)
class TestAbinitHetero:

    model_args = [
        "--zdim",
        "4",
        "--lr",
        ".001",
        "--dim",
        "16",
        "--layers",
        "2",
        "--pe-dim",
        "4",
        "--t-extent",
        "4.0",
        "--t-ngrid",
        "2",
        "--nkeptposes",
        "4",
    ]
    quarter_turn = TestAbinitHomo.quarter_turn
    run_abinit = TestAbinitHomo.run_abinit

    def get_outdir(self, tmpdir_factory, particles, ctf, indices):
        dirname = os.path.join("AbinitHet", particles.label, ctf.label, indices.label)
        odir = os.path.join(tmpdir_factory.getbasetemp(), dirname)
        os.makedirs(odir, exist_ok=True)

        return odir

    def test_train_model(self, tmpdir_factory, particles, ctf, indices):
        """Train the initial heterogeneous model."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        args = [
            particles.path,
            "-o",
            outdir,
            *self.model_args,
            "--num-epochs",
            "3",
            "--epochs-pose-search",
            "1",
            "--n-imgs-pretrain",
            "10",
            "--no-analysis",
            "--checkpoint",
            "1",
        ]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        abinit.main(parser.parse_args(args))

        assert os.path.exists(os.path.join(outdir, "weights.2.pkl"))
        assert os.path.exists(os.path.join(outdir, "weights.3.pkl"))
        assert not os.path.exists(os.path.join(outdir, "analyze.2"))
        assert not os.path.exists(os.path.join(outdir, "analyze.3"))

    @pytest.mark.parametrize(
        "epoch, vol_start_index",
        [(3, 1), (2, 1)],
        ids=["epoch.3,volstart.1", "epoch.2,volstart.1"],
    )
    def test_analyze(
        self, tmpdir_factory, particles, ctf, indices, epoch, vol_start_index
    ):
        """Produce standard analyses for a particular epoch."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        analyze.add_args(parser)
        analyze.main(
            parser.parse_args(
                [
                    outdir,
                    str(epoch),  # Epoch number to analyze - 1-indexed
                    "--pc",
                    "3",  # Number of principal component traversals to generate
                    "--ksample",
                    "10",  # Number of kmeans samples to generate
                    "--vol-start-index",
                    str(vol_start_index),
                ]
            )
        )

        kmeans_dir = os.path.join(outdir, f"analyze.{epoch}", "kmeans10")
        for i in range(vol_start_index, 10 + vol_start_index):
            assert os.path.exists(os.path.join(kmeans_dir, f"vol_{i:03d}.mrc"))
        assert not os.path.exists(
            os.path.join(kmeans_dir, f"vol_{(10 + vol_start_index):03d}.mrc")
        )

    def test_load_checkpoint(self, tmpdir_factory, particles, ctf, indices):
        """Load a checkpoint and continue training."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        new_outdir = os.path.join(outdir, "checkpoint")
        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        args = [
            particles.path,
            "-o",
            new_outdir,
            "--load",
            os.path.join(outdir, "weights.3.pkl"),
            *self.model_args,
            "--num-epochs",
            "5",
            "--checkpoint",
            "3",
        ]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        abinit.main(parser.parse_args(args))
        assert not os.path.exists(os.path.join(new_outdir, "weights.4.pkl"))
        assert os.path.exists(os.path.join(new_outdir, "weights.5.pkl"))
        assert not os.path.exists(os.path.join(new_outdir, "analyze.4"))
        assert os.path.exists(os.path.join(new_outdir, "analyze.5"))

    def test_load_pose_search_checkpoint(self, tmpdir_factory, particles, ctf, indices):
        """Continue from the checkpoint of the last epoch of pose search.

        The poses that pose search found are in the pose file saved with it, and
        the conformations trained with them are in its conformation table.
        """

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        stopped = os.path.join(outdir, "stopped-after-pose-search")
        os.makedirs(stopped)
        shutil.copy(os.path.join(outdir, "weights.1.pkl"), stopped)
        shutil.copy(os.path.join(outdir, "pose.1.pkl"), stopped)
        epochs = ["--num-epochs", "2", "--epochs-pose-search", "1"]
        log = self.run_abinit(
            particles, ctf, indices, stopped, "--load", "latest", *epochs
        )

        # its first SGD epoch has the poses and the conformations of the first run
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.2.pkl"))
        new_rots, new_trans = utils.load_pkl(os.path.join(stopped, "pose.2.pkl"))
        assert np.abs(rots - np.eye(3)).max() > 0.5  # not those of a new table
        np.testing.assert_allclose(new_rots, rots, atol=0.05)
        np.testing.assert_allclose(new_trans, trans, atol=1e-3)
        pose_file = os.path.join(stopped, "pose.1.pkl")
        assert f"Initializing pose table from {pose_file}" in log
        z = utils.load_pkl(os.path.join(outdir, "z.2.pkl"))
        new_z = utils.load_pkl(os.path.join(stopped, "z.2.pkl"))
        np.testing.assert_allclose(new_z, z, atol=1e-6)

    def test_load_checkpoint_with_poses_and_rates(
        self, tmpdir_factory, particles, ctf, indices
    ):
        """Continue from an SGD checkpoint with other poses and learning rates."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        checkpoint = os.path.join(outdir, "weights.2.pkl")
        epochs = ["--num-epochs", "3", "--epochs-pose-search", "1"]
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.2.pkl"))
        given_rots, given_trans = rots @ self.quarter_turn, trans + 0.01
        given = os.path.join(outdir, "given.2.pkl")
        utils.save_pkl((given_rots, given_trans), given)
        # the conformations of epoch 3 are those in the conformation table saved
        # in the checkpoint
        z = utils.load_pkl(os.path.join(outdir, "z.3.pkl"))

        # poses given with --load-poses replace those of the trained pose table,
        # and the conformation table goes on training
        new_outdir = os.path.join(outdir, "checkpoint-given-poses")
        args = ["--load", checkpoint, "--load-poses", given, *epochs, "--lr", "0.002"]
        args += ["--lr-rot-table", "0.0005", "--lr-trans-table", "0.02"]
        args += ["--lr-conf-table", "0.02"]
        log = self.run_abinit(particles, ctf, indices, new_outdir, *args)
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.3.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=0.05)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-3)
        assert f"pose table of {checkpoint} with those in {given}." in log
        new_z = utils.load_pkl(os.path.join(new_outdir, "z.3.pkl"))
        np.testing.assert_allclose(new_z, z, atol=1e-6)

        # the learning rates given replace those saved with the optimizers
        new_weights = os.path.join(new_outdir, "weights.3.pkl")
        new = torch.load(new_weights, weights_only=False)["optimizers_state_dict"]
        rates = {
            key: [g["lr"] for g in opt["param_groups"]] for key, opt in new.items()
        }
        assert rates == {
            "hypervolume": [0.002],
            "pose_table": [0.0005, 0.02],
            "conf_table": [0.02],
        }
        for option, saved_rate in [
            ("--lr 0.002", 0.001),
            ("--lr-rot-table 0.0005", 0.001),
            ("--lr-trans-table 0.02", 0.001),
            ("--lr-conf-table 0.02", 0.01),
        ]:
            assert f"Training with {option}, not with the {saved_rate} saved in" in log
        # unlike that of the pose table, the optimizer of the conformation table
        # keeps its moments: it ends where it did in the first run
        weights = os.path.join(outdir, "weights.3.pkl")
        first = torch.load(weights, weights_only=False)["optimizers_state_dict"]
        steps = new["conf_table"]["state"][0]["step"]
        assert steps == first["conf_table"]["state"][0]["step"]

        # without --load-poses the trained pose table goes on training too
        new_outdir = os.path.join(outdir, "checkpoint-new-rates")
        args = ["--load", checkpoint, *epochs, "--lr-pose-table", "0.0005"]
        log = self.run_abinit(particles, ctf, indices, new_outdir, *args)
        rots, trans = utils.load_pkl(os.path.join(outdir, "pose.3.pkl"))
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.3.pkl"))
        np.testing.assert_allclose(new_rots, rots, atol=0.05)
        np.testing.assert_allclose(new_trans, trans, atol=1e-3)
        new_z = utils.load_pkl(os.path.join(new_outdir, "z.3.pkl"))
        np.testing.assert_allclose(new_z, z, atol=1e-6)
        assert "Loading poses from" not in log
        assert "Training with --lr-conf-table" not in log

        # a run that uses a conformation encoder cannot go on from this one
        new_outdir = os.path.join(outdir, "checkpoint-conf-encoder")
        args = ["--load", checkpoint, *epochs, "--use-conf-encoder"]
        with pytest.raises(ValueError, match="state of the `conf_encoder` optimizer"):
            self.run_abinit(particles, ctf, indices, new_outdir, *args)

    def test_load_poses(self, tmpdir_factory, particles, ctf, indices):
        """Start training from given poses and conformations.

        Pose search replaces the poses; without it SGD starts from them.
        """

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        new_outdir = os.path.join(outdir, "checkpoint-poses")
        parser = argparse.ArgumentParser()
        abinit.add_args(parser)
        args = [
            particles.path,
            "-o",
            new_outdir,
            "--load-poses",
            os.path.join(outdir, "pose.1.pkl"),
            *self.model_args,
            "--num-epochs",
            "4",
            "--epochs-pose-search",
            "2",
            "--checkpoint",
            "2",
            "--no-analysis",
        ]
        if ctf.path is not None:
            args += ["--ctf", ctf.path]
        if indices.path is not None:
            args += ["--ind", indices.path]

        abinit.main(parser.parse_args(args))
        assert not os.path.exists(os.path.join(new_outdir, "weights.3.pkl"))
        assert os.path.exists(os.path.join(new_outdir, "weights.4.pkl"))
        assert not os.path.exists(os.path.join(new_outdir, "analyze.4"))

        # pose search replaces the given poses, and SGD starts from those it finds
        with open(os.path.join(new_outdir, "run.log")) as f:
            log = f.read()
        poses = os.path.join(outdir, "pose.1.pkl")
        assert f"Pose search in epochs 1 to 2 replaces the poses in {poses}." in log
        assert "Taking the shifts in" not in log
        rots, _ = utils.load_pkl(os.path.join(new_outdir, "pose.2.pkl"))
        new_rots, _ = utils.load_pkl(os.path.join(new_outdir, "pose.4.pkl"))
        np.testing.assert_allclose(new_rots, rots, atol=0.05)

        # without pose search, SGD starts from the given poses and conformations
        rots, trans = utils.load_pkl(poses)
        given_rots, given_trans = rots @ self.quarter_turn, trans + 0.01
        given = os.path.join(outdir, "given.1.pkl")
        utils.save_pkl((given_rots, given_trans), given)
        given_conf = os.path.join(outdir, "z.3.pkl")
        new_outdir = os.path.join(outdir, "given-poses-and-conformations")
        args = ["--load-poses", given, "--initial-conf", given_conf]
        args += ["--num-epochs", "1", "--epochs-pose-search", "0"]
        log = self.run_abinit(particles, ctf, indices, new_outdir, *args)
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.0.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=1e-6)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-6)
        new_rots, new_trans = utils.load_pkl(os.path.join(new_outdir, "pose.1.pkl"))
        np.testing.assert_allclose(new_rots, given_rots, atol=0.05)
        np.testing.assert_allclose(new_trans, given_trans, atol=1e-3)
        assert f"Taking the shifts in {given} as fractions of the box" in log
        new_z = utils.load_pkl(os.path.join(new_outdir, "z.1.pkl"))
        np.testing.assert_allclose(new_z, utils.load_pkl(given_conf), atol=1e-6)
        assert "Initializing conformation table from given z's" in log

    @pytest.mark.parametrize("nb_lbl", ["cryoDRGN_figures", "cryoDRGN_filtering"])
    def test_notebooks(self, tmpdir_factory, particles, ctf, indices, nb_lbl):
        """Execute the demonstration Jupyter notebooks produced by analysis."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        orig_cwd = os.path.abspath(os.getcwd())
        os.chdir(os.path.join(outdir, "analyze.2"))
        assert os.path.exists(f"{nb_lbl}.ipynb"), "Upstream tests have failed!"

        with open(f"{nb_lbl}.ipynb") as ff:
            nb_in = nbformat.read(ff, nbformat.NO_CONVERT)

        ExecutePreprocessor(timeout=600, kernel_name="python3").preprocess(nb_in)
        os.chdir(orig_cwd)

    @pytest.mark.parametrize("plotind", [False, True], ids=["dontsave.ind", "save.ind"])
    @pytest.mark.parametrize(
        "epoch",
        [
            2,
            pytest.param(
                None,
                marks=pytest.mark.xfail(
                    raises=ValueError, reason="missing analysis epoch"
                ),
            ),
        ],
        ids=["epoch.2", "epoch.None"],
    )
    def test_interactive_filtering(
        self, tmpdir_factory, particles, ctf, indices, epoch, plotind
    ):
        """Launch interface for filtering particles using model covariates."""

        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        filter.add_args(parser)
        args = [outdir, "--force"]
        if epoch is not None:
            args += ["--epoch", str(epoch)]
            sel_dir = os.path.join(outdir, f"analyze.{epoch}")
        else:
            sel_dir = os.path.join(outdir, "analyze.3")
        args += ["--sel-dir", sel_dir]

        if plotind:
            ind_fl = os.path.join(outdir, "tmp_ind_test.pkl")
            with open(ind_fl, "wb") as f:
                pickle.dump(np.array([1, 2]), f)
            args += ["--plot-inds", ind_fl]

        filter.main(parser.parse_args(args))
        if plotind:
            assert os.path.exists(os.path.join(sel_dir, "indices.pkl"))
            with open(os.path.join(sel_dir, "indices.pkl"), "rb") as f:
                inds = pickle.load(f)
            assert isinstance(inds, np.ndarray)
            assert len(inds) == 2
            assert os.path.exists(os.path.join(sel_dir, "indices_inverse.pkl"))
            with open(os.path.join(sel_dir, "indices_inverse.pkl"), "rb") as f:
                inv_inds = pickle.load(f)
            assert isinstance(inv_inds, np.ndarray)
        else:
            assert not os.path.exists(os.path.join(sel_dir, "indices.pkl"))
            assert not os.path.exists(os.path.join(sel_dir, "indices_inverse.pkl"))

    def test_graph_traversal(self, tmpdir_factory, particles, ctf, indices):
        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        graph_traversal.add_args(parser)
        args = parser.parse_args(
            [
                os.path.join(outdir, "z.3.pkl"),
                "--anchors",
                "3",
                "5",
                "8",
                "--max-neighbors",
                "50",
                "--avg-neighbors",
                "50",
                "--outind",
                os.path.join(outdir, "graph_traversal_path.3.txt"),
                "--outtxt",
                os.path.join(outdir, "graph_traversal_zpath.3.txt"),
            ]
        )
        graph_traversal.main(args)

    def test_analyze_landscape(self, tmpdir_factory, particles, ctf, indices):
        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        analyze_landscape.add_args(parser)
        args = parser.parse_args(
            [
                outdir,
                "3",
                "--sketch-size",
                "10",
                "-M",
                "3",
                "--pc-dim",
                "5",
                "--downsample",
                "64",
            ]
        )
        analyze_landscape.main(args)

        assert os.path.exists(os.path.join(outdir, "landscape.3"))
        assert os.path.exists(os.path.join(outdir, "landscape.3", "umap.pkl"))
        assert os.path.exists(os.path.join(outdir, "landscape.3", "vol_pca_obj.pkl"))
        assert os.path.exists(os.path.join(outdir, "landscape.3", "kmeans10"))
        for i in range(1, 11):
            assert os.path.exists(
                os.path.join(outdir, "landscape.3", "kmeans10", f"vol_{i:03d}.mrc")
            )

    def test_analyze_landscape_full(self, tmpdir_factory, particles, ctf, indices):
        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        analyze_landscape_full.add_args(parser)
        args = parser.parse_args([outdir, "3", "-N", "10", "--downsample", "64"])
        analyze_landscape_full.main(args)

        landfull_dir = os.path.join(outdir, "landscape.3", "landscape_full")
        assert os.path.exists(os.path.join(landfull_dir, "vol_pca_sampled.pkl"))
        assert os.path.exists(os.path.join(landfull_dir, "z.sampled.pkl"))

    def test_eval_volume(self, tmpdir_factory, particles, ctf, indices):
        """Parity with legacy abinit: eval_vol along graph-traversal z-path (new abinit config)."""
        outdir = self.get_outdir(tmpdir_factory, particles, indices, ctf)
        parser = argparse.ArgumentParser()
        eval_vol.add_args(parser)
        args = parser.parse_args(
            [
                os.path.join(outdir, "weights.3.pkl"),
                "--config",
                os.path.join(outdir, "config.yaml"),
                "--zfile",
                os.path.join(outdir, "graph_traversal_zpath.3.txt"),
                "-o",
                os.path.join(outdir, "eval_vols"),
            ]
        )
        expected_n_vols = np.atleast_2d(
            np.loadtxt(os.path.join(outdir, "graph_traversal_zpath.3.txt"))
        ).shape[0]
        eval_vol.main(args)
        eval_dir = os.path.join(outdir, "eval_vols")
        assert os.path.isdir(eval_dir)
        generated_vols = sorted(
            f
            for f in os.listdir(eval_dir)
            if f.startswith("vol_") and f.endswith(".mrc")
        )
        assert generated_vols, "eval_vol did not produce any .mrc outputs"
        assert len(generated_vols) == expected_n_vols
        shutil.rmtree(outdir)
