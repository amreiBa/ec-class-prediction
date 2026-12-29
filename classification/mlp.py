import h5py
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
import tensorflow as tf
from sklearn.metrics import confusion_matrix, matthews_corrcoef
from sklearn.utils import resample
from tensorflow.keras import callbacks, layers, models, regularizers

FASTA_PATH = "data/combined_with_split.fasta"
H5_PATH = "data/combined_with_split_prot_t5.h5"
MODEL_SAVE_PATH = "models/enzyme_ec_fnn.h5"
SEED = 42

np.random.seed(SEED)
tf.random.set_seed(SEED)


def get_fasta_labels(fasta_path: str) -> dict[str, str]:
    """Extract sequence IDs and split labels ('train', 'validation', 'test') from FASTA headers."""
    id_to_label = {}
    with open(fasta_path, "r") as f:
        for line in f:
            if line.startswith(">"):
                parts = line[1:].strip().split()
                if len(parts) >= 2:
                    seq_id = parts[0].split("|")[0]
                    label = parts[1].split("=")[1]
                    id_to_label[seq_id] = label
    return id_to_label


def map_h5_keys_to_labels(h5_path: str, id_to_label: dict[str, str]) -> dict[str, list[str]]:
    """Group HDF5 keys by dataset split."""
    split_groups = {"train": [], "validation": [], "test": []}
    with h5py.File(h5_path, "r") as h5:
        for full_id in h5.keys():
            short_id = full_id.split("|")[0]
            label = id_to_label.get(short_id)
            if label in split_groups:
                split_groups[label].append(full_id)
    return split_groups


def load_filtered_data(file_path: str, split_groups: dict[str, list[str]]):
    """Load ProtT5 embeddings and EC main class labels (1–7), skipping non-enzymes."""
    data_out = {
        "train": {"X": [], "y": []},
        "validation": {"X": [], "y": []},
        "test": {"X": [], "y": []},
    }

    with h5py.File(file_path, "r") as f:
        print(f"Loading data from {file_path}...")
        for split_name, ids in split_groups.items():
            for full_id in ids:
                parts = full_id.split("|")
                if len(parts) < 2:
                    continue
                ec_number = parts[1]
                if ec_number.lower() == "nan":
                    continue
                try:
                    first_digit = int(ec_number.split(".")[0])
                    data_out[split_name]["X"].append(np.array(f[full_id]))
                    data_out[split_name]["y"].append(first_digit)
                except (ValueError, IndexError):
                    continue

    return (
        np.array(data_out["train"]["X"]),
        np.array(data_out["train"]["y"]) - 1,
        np.array(data_out["validation"]["X"]),
        np.array(data_out["validation"]["y"]) - 1,
        np.array(data_out["test"]["X"]),
        np.array(data_out["test"]["y"]) - 1,
    )


def create_functional_mlp(input_dim: int = 1024, num_classes: int = 7) -> models.Model:
    """Build a functional MLP with a residual connection for EC class prediction."""
    inputs = layers.Input(shape=(input_dim,))
    l2_reg = regularizers.l2(0.001)

    # Block 1
    x = layers.Dense(512, activation="gelu", kernel_regularizer=l2_reg)(inputs)
    x = layers.BatchNormalization()(x)
    x = layers.Dropout(0.4)(x)

    # Block 2 (with residual connection)
    shortcut = layers.Dense(256, kernel_regularizer=l2_reg)(x)
    x = layers.Dense(256, activation="gelu", kernel_regularizer=l2_reg)(x)
    x = layers.BatchNormalization()(x)
    x = layers.Add()([x, shortcut])
    x = layers.Activation("gelu")(x)
    x = layers.Dropout(0.3)(x)

    # Block 3
    x = layers.Dense(128, activation="gelu", kernel_regularizer=l2_reg)(x)
    x = layers.Dropout(0.2)(x)

    # Output
    outputs = layers.Dense(num_classes, activation="softmax")(x)

    model = models.Model(inputs=inputs, outputs=outputs)
    model.compile(
        optimizer=tf.keras.optimizers.AdamW(learning_rate=0.001, weight_decay=0.01),
        loss="sparse_categorical_crossentropy",
        metrics=["accuracy"],
    )
    return model


def plot_history(history) -> None:
    """Plot training and validation loss curves."""
    plt.figure(figsize=(7, 5))
    plt.plot(history.history["loss"], label="Train Loss")
    plt.plot(history.history["val_loss"], label="Validation Loss")
    plt.title("Model Loss")
    plt.xlabel("Epoch")
    plt.ylabel("Loss")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.show()


def bootstrap_evaluate(
    x_data: np.ndarray,
    y_data: np.ndarray,
    model: models.Model,
    split_name: str = "Validation",
    n_bootstrap: int = 100,
) -> None:
    """Estimate MCC mean and standard error using bootstrapping."""
    mcc_scores = []
    for i in range(n_bootstrap):
        x_bs, y_bs = resample(x_data, y_data, replace=True, random_state=SEED + i)
        y_pred_bs = np.argmax(model.predict(x_bs, verbose=0), axis=1)
        mcc_scores.append(matthews_corrcoef(y_bs, y_pred_bs))

    mcc_mean = np.mean(mcc_scores)
    mcc_se = np.std(mcc_scores) / np.sqrt(n_bootstrap)
    print(f"Bootstrapped {split_name} MCC: {mcc_mean:.3f} ± {mcc_se:.3f}")

    plt.figure(figsize=(5, 5))
    plt.bar(["MCC"], [mcc_mean], yerr=[mcc_se], capsize=8, color="#4c72b0", alpha=0.8)
    plt.ylabel("Score")
    plt.title(f"Bootstrapped {split_name} (n={n_bootstrap})\nMean ± SE")
    plt.ylim(0, 1)
    plt.text(0, mcc_mean + mcc_se + 0.02, f"{mcc_mean:.2f} ± {mcc_se:.2f}", ha="center")
    plt.tight_layout()
    plt.show()


def plot_confusion_matrix(y_true: np.ndarray, y_pred: np.ndarray) -> None:
    """Plot normalized confusion matrix for EC main classes 1–7."""
    cm = confusion_matrix(y_true, y_pred, normalize="true")
    class_labels = [1, 2, 3, 4, 5, 6, 7]

    plt.figure(figsize=(9, 7))
    sns.heatmap(
        cm,
        annot=True,
        fmt=".2%",
        cmap="Blues",
        xticklabels=class_labels,
        yticklabels=class_labels,
    )
    plt.title("Enzyme Classification Confusion Matrix")
    plt.ylabel("Actual Category")
    plt.xlabel("Predicted Category")
    plt.tight_layout()
    plt.show()


def main() -> None:
    labels_dict = get_fasta_labels(FASTA_PATH)
    split_indices = map_h5_keys_to_labels(H5_PATH, labels_dict)

    print(f"Entries in Train:      {len(split_indices['train'])}")
    print(f"Entries in Validation: {len(split_indices['validation'])}")
    print(f"Entries in Test:       {len(split_indices['test'])}")

    X_train, y_train, X_val, y_val, X_test, y_test = load_filtered_data(H5_PATH, split_indices)

    model = create_functional_mlp()
    early_stop = callbacks.EarlyStopping(monitor="val_loss", patience=7, restore_best_weights=True)
    lr_reducer = callbacks.ReduceLROnPlateau(monitor="val_loss", factor=0.5, patience=3, min_lr=1e-6)

    print("Starting training...")
    history = model.fit(
        X_train,
        y_train,
        validation_data=(X_val, y_val),
        epochs=50,
        batch_size=128,
        callbacks=[early_stop, lr_reducer],
    )

    model.save(MODEL_SAVE_PATH)
    print(f"Model saved to {MODEL_SAVE_PATH}")

    y_pred_classes = np.argmax(model.predict(X_test), axis=1)
    print(f"Test MCC: {matthews_corrcoef(y_test, y_pred_classes):.4f}")

    plot_history(history)
    bootstrap_evaluate(X_val, y_val, model, split_name="Validation")
    bootstrap_evaluate(X_test, y_test, model, split_name="Test")
    plot_confusion_matrix(y_test, y_pred_classes)


if __name__ == "__main__":
    main()
