"""RHCNet loader/inference (reimplemented; repo code and notebooks are never executed).
Weights pickle goes through a whitelist unpickler; the h5 is read via compile=False (no Lambda layers)."""
import io, os, pickle, sys
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
import numpy as np
import tensorflow as tf

OUT = ["mPAP>20", "PCWP>15", "PVR>3", "CO"]
ALLOWED = {("numpy.core.multiarray", "_reconstruct"), ("numpy", "ndarray"), ("numpy", "dtype")}

class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) in ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"blocked global {module}.{name}")

def build(h5_path, pkl_path, head_relu=True):
    """Returns a Keras model: normalized (N,5000,12) -> (N,4) LOGITS."""
    base = tf.keras.models.load_model(h5_path, custom_objects={"swish": tf.nn.swish}, compile=False)
    x = base.get_layer("embed").output
    for d in (64, 48, 24):
        x = tf.keras.layers.Dense(d)(tf.nn.relu(x))
    # final_activation='relu' = original (pre-2023) RHCNet head, reproduces the published example to <1e-6.
    # Current main-branch hnet.py omits this ReLU (None reproduces that variant).
    x = tf.nn.relu(x) if head_relu else x
    m = tf.keras.Model(base.inputs, tf.keras.layers.Dense(4)(x))
    with open(pkl_path, "rb") as f:
        w = SafeUnpickler(io.BytesIO(f.read())).load()
    mw = m.get_weights()
    shapes = [a.shape for a in w]
    assert len(w) == len(mw), (len(w), len(mw))
    assert shapes == [a.shape for a in mw], [(i, a, b.shape) for i, (a, b) in enumerate(zip(shapes, mw)) if a != b.shape]
    assert all(np.isfinite(a).all() for a in w)
    m.set_weights(w)
    return m

def normalize(x):
    """Per-ECG mean/SD over ALL samples and leads jointly, as RHCNet does. x: (5000,12)."""
    x = np.asarray(x, dtype=np.float64)
    return ((x - x.mean()) / x.std()).astype(np.float32)
